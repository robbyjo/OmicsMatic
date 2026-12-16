#!/usr/bin/env python3
"""Build a bounded chr19 reference panel, run the published executable, and check all ordinary Java outputs."""
import argparse
import csv
import gzip
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import zipfile

CELLS = ('Hepatocytes', 'monocytes', 'Macrophages')
REGIONS = (('ldlr', 10580000, 11640000), ('apoe', 44450000, 45450000))


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def prepare(refs, out):
    out.mkdir()
    genes = {}
    for label, left, right in REGIONS:
        refs_data = json.loads((refs / (label + '.json')).read_text())
        for row in refs_data['ncbiRefSeqCurated']:
            start, end = row['txStart'], row['txEnd']
            pos = start + 1 if row['strand'] == '+' else end
            if not row['name'].startswith('NM_') or not left <= pos <= right:
                continue
            # Longest spliced-locus span; deterministic transcript ID breaks ties.
            gene, key = row['name2'], (end - start, row['name'])
            if gene not in genes or key > genes[gene][0]:
                genes[gene] = (key, pos)
    expr = {}
    with zipfile.ZipFile(refs / 'hpa-v23.zip') as z:
        with z.open('rna_single_cell_type.tsv') as inp:
            for row in csv.DictReader(io.TextIOWrapper(inp), delimiter='\t'):
                g, cell = row['Gene name'], row['Cell type']
                if g in genes:
                    cells = expr.setdefault(g, {})
                    if cell in cells:
                        raise ValueError('Ambiguous HPA gene-name mapping: ' + g)
                    cells[cell] = float(row['nTPM'])
    assocs = table(refs / 'finngen-chd.tsv')
    sampled = []
    for label, left, right in REGIONS:
        local = [r for r in assocs if left - 500000 <= int(r['pos']) <= right + 500000]
        sampled.extend(local[::20])
    with (out / 'features.tsv').open('w') as f, (out / 'associations.tsv').open('w') as a:
        f.write('feature\t' + '\t'.join(CELLS) + '\tbaseline\n')
        a.write('feature\tvariant\tlog_bf\tlog_prior\tproximal\n')
        for gene, (_, tss) in sorted(genes.items()):
            e = expr.get(gene, {})
            if len(e) != 81 or not all(k in e for k in CELLS):
                continue
            transformed = {k: math.log1p(v) for k, v in e.items()}
            values = [transformed[k] for k in CELLS] + [sum(transformed.values()) / len(e)]
            f.write(gene + '\t' + '\t'.join(map(str, values)) + '\n')
            for r in sampled:
                d = abs(int(r['pos']) - tss)
                if d > 500000:
                    continue
                v, b, w = float(r['sebeta']) ** 2, float(r['beta']), .2 ** 2
                shrink = w / (v + w)
                bf = .5 * (math.log(v / (v + w)) + shrink * b*b/v)
                variant = ':'.join(r[k] for k in ('#chrom','pos','ref','alt'))
                a.write(f'{gene}\t{variant}\t{bf:.17g}\t{-d / 100000:.17g}\t{int(d <= 10000)}\n')
    summary = dict(original_variants=len(assocs), sampled_variants=len(sampled), cell_types=list(CELLS),
                   features=len(table(out/'features.tsv')), association_rows=len(table(out/'associations.tsv')))
    print(json.dumps(summary))


def subset(panel, out, condition):
    out.mkdir()
    rows = table(panel/'associations.tsv')
    if condition == 'ldlr':
        rows = [r for r in rows if int(r['variant'].split(':')[1]) < 20000000]
    elif condition == 'moderate':
        rows = [r for r in rows if float(r['log_bf']) < 5]
    else:
        raise ValueError('Unknown sensitivity')
    genes = {r['feature'] for r in rows}
    for name, records in [('associations',rows),('features',[r for r in table(panel/'features.tsv') if r['feature'] in genes])]:
        with (out/(name+'.tsv')).open('w') as f:
            writer=csv.DictWriter(f,records[0].keys(),delimiter='\t',lineterminator='\n')
            writer.writeheader()
            writer.writerows(records)


def stock(panel, out, executable):
    out.mkdir()
    fs, rows = table(panel/'features.tsv'), table(panel/'associations.tsv')
    ids = {f['feature']: i+1 for i,f in enumerate(fs)}
    with gzip.open(out/'associations.gz','wt') as fh:
        for row in rows:
            fh.write('\t'.join([str(ids[row['feature']]),row['log_bf'],row['log_prior'],row['proximal']])+'\n')
    for cell in CELLS:
        with gzip.open(out/(cell+'.gz'),'wt') as fh:
            for row in fs:
                fh.write(row[cell]+'\t'+row['baseline']+'\n')
        profiles = [('', 'S')] + ([('-binary','C2')] if cell==CELLS[0] else [])
        for suffix, spec in profiles:
            cmd = [str(executable),'--ab-feature-level','1','100','-r',str(len(rows)),'-f',str(len(fs)),
                   '-i',str(out/'associations.gz'),'-c','I,B,O,'+spec,'-j',str(out/(cell+'.gz')),
                   '-d','N0,N0','-o',str(out/(cell+suffix)),'-p']
            subprocess.run(cmd,check=True)


def doubles(path):
    buf=path.read_bytes()
    return struct.unpack('='+str(len(buf)//8)+'d',buf)


def compare(panel, stock_dir, java_all, java_binary):
    import numpy as np
    from scipy.special import erfc
    from scipy.stats import false_discovery_control
    rows = table(panel/'associations.tsv')
    grouping = table(panel/'features.tsv')
    profiles = []
    pvals = []
    for name in [*CELLS,CELLS[0]+'-binary']:
        binary=name.endswith('-binary')
        cell=name.removesuffix('-binary')
        orig=stock_dir/name
        dest=java_binary if binary else java_all
        stock_log = dict(line.split(':',1) for line in (orig/'log.txt').read_text().splitlines())
        if int(stock_log['N iterations ']) < 0:
            status=json.loads((dest/'analysis-status.json').read_text())
            assert binary and status['exit_code']==2 and not (dest/'enrichment.tsv').exists()
            profiles.append(dict(profile=name, upstream_iterations=int(stock_log['N iterations ']), native_status=status['status'],
                                 native_exit=status['exit_code'], native_scientific_table_returned=False))
            continue
        def expected(file):
            return [r for r in table(dest/file) if r['cell_type']==cell]
        def diff(xs,ys):
            assert len(xs)==len(ys) and len(xs)>0
            return max(abs(float(x)-float(y)) for x,y in zip(xs,ys))
        filt = expected('coefficients.tsv')
        coef = [r['estimate'] for r in filt if r['level']=='feature']
        stock = doubles(orig/'feature_level.bin')
        info = np.array(stock[3:]).reshape((3,3),order='F')
        se = float(np.sqrt(np.linalg.inv(info)[1,1]))
        p = float(erfc(abs(stock[1]/se)/math.sqrt(2)))
        fit=expected('fit.tsv')[0]
        genes = expected('features.tsv')
        assert [r['feature'] for r in genes]==[r['feature'] for r in grouping]
        with gzip.open(orig/'Z1.gz','rt') as f: z=list(map(float,f))
        with gzip.open(orig/'pp.gz','rt') as f: truth=[line.rstrip().split('\t') for line in f]
        post=expected('variants.tsv')
        assert len(post)==len(rows)==len(truth)
        assert [(r['feature'],r['variant']) for r in post]==[(r['feature'],r['variant']) for r in rows]
        assert all(int(v['input_row'])==i for i,v in enumerate(post,1))
        effect=expected('enrichment.tsv')[0]
        assert int(fit['iteration'])==int(stock_log['N iterations '])
        result=dict(profile=name, variants=len(rows), features=len(genes), iterations=int(fit['iteration']),
                    raw_feature_coefficients=list(stock[:3]), workflow_se=se, workflow_p=p,
                    max_coef_diff=diff(coef,stock[:3]), max_information_diff=diff([r['information'] for r in expected('information.tsv')],info.flatten()),
                    max_interval_and_p_diff=diff([effect[k] for k in ['log_or','std_error','lower_95','upper_95','p_value']],
                            [stock[1],se,stock[1]-1.96*se,stock[1]+1.96*se,p]),
                    max_prior_diff=diff([r['feature_prior'] for r in genes],doubles(orig/'Pi1.bin')),
                    max_gene_posterior_diff=diff([r['feature_posterior'] for r in genes],z),
                    max_variant_prior_diff=diff([r['prior_given_feature'] for r in post],[r[1] for r in truth]),
                    max_variant_posterior_diff=diff([r['posterior'] for r in post],[r[3] for r in truth]))
        from scipy.special import logsumexp
        import itertools
        log_region = []
        conditional = []
        for _, items in itertools.groupby(rows,key=lambda r:r['feature']):
            entries = list(items)
            # Posterior arrays use the final E step before the coefficient update.
            if not binary:
                offsets = np.array([float(r['log_prior']) for r in entries])
                b = np.array([float(r['log_bf']) for r in entries])
                log_region.append(logsumexp(offsets+b)-logsumexp(offsets))
                conditional.extend(np.exp(offsets+b-logsumexp(offsets+b)))
        if not binary:
            result['max_log_RBF_diff']=diff([g['log_regional_bf'] for g in genes],log_region)
            result['max_conditional_SNP_diff']=diff([s['posterior_given_feature'] for s in post],conditional)
            assert result['max_log_RBF_diff']<1e-9 and result['max_conditional_SNP_diff']<1e-9
        assert result['max_coef_diff']<1e-7 and result['max_information_diff']<1e-7
        assert result['max_interval_and_p_diff']<1e-6 and result['max_prior_diff']<1e-8
        assert max(result[k] for k in ['max_gene_posterior_diff','max_variant_prior_diff','max_variant_posterior_diff'])<5.01e-7
        if binary:
            result['max_peak_coef_diff']=diff([r['estimate'] for r in filt if r['level']=='variant'],[doubles(orig/'variant_level.bin')[0]])
            assert result['max_peak_coef_diff']<1e-7
        else:
            pvals.append(p)
        profiles.append(result)
    bh=diff([r['fdr'] for r in table(java_all/'enrichment.tsv')],false_discovery_control(pvals))
    assert bh<1e-7
    print(json.dumps(dict(profiles=profiles, max_bh_diff=bh),indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest='command',required=True)
    for cmd,args in [('prepare',['refs','out']),('subset',['panel','out','condition']),('stock',['panel','out','executable']),('compare',['panel','stock_dir','java_all','java_binary'])]:
        opts=commands.add_parser(cmd)
        for arg in args:
            opts.add_argument(arg,type=str if arg=='condition' else Path)
    args=vars(parser.parse_args())
    globals()[args.pop('command')](**args)
