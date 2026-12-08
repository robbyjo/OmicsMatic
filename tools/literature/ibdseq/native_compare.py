"""Compare every selected-pair marker LOD and segment to the published IBDseq r1206 JAR."""
import argparse
from collections import Counter
import csv
import hashlib
import itertools
import json
from pathlib import Path
import subprocess


def sha(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def tsv(p):
    with p.open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')


PROFILES = {
    'default': (500, .15, .001, .25, 3, 0),
    'less-ld-pruning': (500, .5, .001, .25, 3, 0),
    'low-lod': (500, .15, .001, .25, 1, 0),
    'trimmed': (500, .5, .002, .15, 1, .6),
    'no-ld': (0, .15, .001, .25, 3, 0)
}


def prepare(a):
    if sha(a.original) != '6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1':
        raise ValueError('Direct publisher JAR identity differs')
    a.out.mkdir()
    trios = list(tsv(a.pedigrees))
    assert len(trios) == 22
    ids = [r[k] for r in trios for k in ('child', 'father', 'mother')]
    assert len(set(ids)) == len(ids) == 66
    requested = [(i,i) for i in ids]
    requested += [(r['child'], r[k]) for r in trios for k in ('father', 'mother')]
    requested += [(trios[0]['child'], trios[-1]['child'])]
    with (a.out/'pairs.tsv').open('x') as out:
        out.write('sample1\tsample2\n')
        out.writelines(x + '\t' + y + '\n' for x,y in requested)
    inputs = dict(vcf=sha(a.vcf), pedigree=sha(a.pedigrees), publisher_jar=sha(a.original), pairs=sha(a.out/'pairs.tsv'))
    (a.out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
    for name,(window,r2,em,ep,lod,trim) in PROFILES.items():
        ref = a.out / name / 'reference'
        ref.mkdir(parents=True)
        args = ['java','-Xmx1500m','-jar',str(a.original),'gt='+str(a.vcf),'out='+str(ref/'segments'),
                'nthreads=1','r2window='+str(window),'r2max='+str(r2),'errormax='+str(em),
                'errorprop='+str(ep),'ibdlod='+str(lod),'ibdtrim='+str(trim)]
        with (ref/'original.log').open('w') as log:
            subprocess.run(args,check=True,stdout=log,stderr=subprocess.STDOUT)
        subprocess.run(['java','-Xmx1500m','-cp',str(a.original),str(Path(__file__).with_name('IbdseqScoreOracle.java')),
                        str(a.vcf),str(a.out/'pairs.tsv'),str(ref/'marker-lods.tsv'),'.','2',str(window),
                        str(r2),str(em),str(ep),str(lod),str(trim),'.'],check=True)


def compare(a):
    checked_inputs = json.loads((a.out/'inputs.json').read_text())
    assert checked_inputs == dict(vcf=sha(a.vcf), pedigree=sha(a.pedigrees), publisher_jar=sha(a.original), pairs=sha(a.out/'pairs.tsv'))
    requested = {tuple(sorted((r['sample1'],r['sample2']))) for r in tsv(a.out/'pairs.tsv')}
    products = {}
    for name,(window,r2,em,ep,lod,trim) in PROFILES.items():
        ref = a.out/name/'reference'
        current = a.out/name/'java'
        subprocess.run(['java','-Xmx1500m','-jar',str(a.jar),'ibdseq','score','--vcf',str(a.vcf),
                        '--pairs',str(a.out/'pairs.tsv'),'--out',str(current),'--r2-window',str(window),'--r2-max',str(r2),
                        '--error-max',str(em),'--error-prop',str(ep),'--ibd-lod',str(lod),'--ibd-trim',str(trim),'--no-config'],check=True)
        cnt = Counter()
        for native,direct in itertools.zip_longest(tsv(current/'markers.tsv'),tsv(ref/'marker-lods.tsv')):
            assert native is not None and direct is not None
            assert all(native[k] == v for k,v in direct.items()), [(k,native[k],v) for k,v in direct.items() if native[k]!=v]
            cnt[native['evidence']] += 1
            if ',' in native['alt']:
                cnt['multi_alt'] += 1
        assert sum(cnt[x] for x in ('missing','included','ld_excluded','discordant_at_ld_exclusion')) > 0
        expected_ld = (ref/'segments.r2.filtered').read_text().splitlines()
        observed_ld = (current/'ld-filtered.tsv').read_text().splitlines()[1:]
        assert expected_ld == observed_ld
        expected = Counter()
        for suffix in ('ibd','hbd'):
            for line in (ref/('segments.'+suffix)).read_text().splitlines():
                a1,_,a2,_,chrom,start,end,score = line.split('\t')
                pair = tuple(sorted((a1,a2)))
                if pair in requested:
                    expected[pair+(suffix.upper(),chrom,start,end,score)] += 1
        observed = Counter()
        for row in tsv(current/'segments.tsv'):
            pair=tuple(sorted((row['sample1'],row['sample2'])))
            observed[pair+(row['mode'],row['chrom'],row['start'],row['end'],format(float(row['lod']),'.2f'))]+=1
        assert expected==observed,(name,list((expected-observed).items())[:3],list((observed-expected).items())[:3])
        products[name]=dict(compared_marker_scores=sum(cnt[x] for x in ('missing','included','ld_excluded','discordant_at_ld_exclusion')),
            evidence=dict(cnt),excluded_ld_markers=len(expected_ld),ibd_segments=sum(v for k,v in observed.items() if k[2]=='IBD'),
            hbd_segments=sum(v for k,v in observed.items() if k[2]=='HBD'),marker_table_sha256=sha(current/'markers.tsv'),
            segments_sha256=sha(current/'segments.tsv'),reference_marker_sha256=sha(ref/'marker-lods.tsv'))
    rec=dict(status='PASS',reference_implementation='IBDseq r1206',inputs=checked_inputs,
             jar_sha256=sha(a.jar),individuals=66,trios=22,prespecified_pairs=len(requested),profiles=products)
    with (a.out/'comparison.json').open('x') as out:
        json.dump(rec,out,indent=2);out.write('\n')


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=('prepare','compare'))
    for k in ('vcf','pedigrees','original','out'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--jar',type=Path)
    args=p.parse_args()
    (prepare if args.action=='prepare' else compare)(args)
