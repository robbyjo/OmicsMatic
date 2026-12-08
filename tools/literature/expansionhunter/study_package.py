"""Compare the shipped ExpansionHunter interface to direct EHv5 calls and independently weighted S5 rows."""
import argparse, collections, concurrent.futures, csv, hashlib, json, subprocess
from pathlib import Path
JAR='97434d5728adcff85e96e68752601c7202df1dcf61b0b62c1a9df6248581b8d1'
def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def main(root,jar):
    root=root.resolve();jar=jar.resolve();assert hashlib.sha256(jar.read_bytes()).hexdigest()==JAR
    base=root/'packaged';base.mkdir(exist_ok=True);refs=root/'refs'
    def job(op,argv,dest):
        if not dest.exists():
            with dest.with_suffix('.log').open('w') as log:
                subprocess.run(list(map(str,['java','-Xmx384m','-jar',jar,'expansionhunter',op,*argv,'--out',dest])),stdout=log,stderr=subprocess.STDOUT,check=True)
    selected=json.loads((root/'panel/selection.json').read_text())
    def compare(n):
        inner=root/'panel'/n;out=base/n
        args=['--reads',inner/'region.bam','--reference',refs/'GRCh38-chr16.fa','--catalog',refs/'P179-ZFHX3-hg38.json','--executable',Path.home()/'.local/opt/omicsmatic/expansionhunter/5.0.0/bin/ExpansionHunter']
        job('original-genotype',args,out)
        fresh=out/'original'
        assert json.loads((fresh/'genotypes.json').read_bytes())==json.loads((inner/'original.json').read_bytes())
        def records(f):return [x for x in f.read_text().splitlines() if not x.startswith('##fileDate=')]
        assert records(fresh/'genotypes.vcf')==records(inner/'original.vcf')
        return n
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:verified=list(pool.map(compare,sorted(selected)))
    print('Verified original calls',len(verified),flush=True)
    rows=table(root/'S5-distribution.tsv');lengths=collections.Counter();motifs=('ggt','gac','agt','cgc')
    for r in rows:lengths[int(r['length'])]+=int(r['count'])
    total=sum(lengths.values());profiles=[]
    for den in (total,2300):
        out=base/('spectrum-'+str(den));args=['--input',root/'S5-distribution.tsv']
        if den!=total:args+=['--denominator',den]
        job('repeat-spectrum',args,out)
        stats=table(out/'summary.tsv')[0];s=table(out/'classes.tsv');l=table(out/'lengths.tsv');m=table(out/'motifs.tsv')
        assert {k:int(v) for k,v in stats.items()}==dict(classes=len(rows),alleles=total,min_length=min(lengths),max_length=max(lengths),denominator=den,unaccounted_alleles=den-total)
        assert len(s)==len(rows) and len(l)==len(lengths) and len(m)==4
        diffs=[]
        for a,b in zip(rows,s):
            assert all(b[k]==v for k,v in a.items());pct=int(a['count'])*100/den;d=pct-float(a['reported_percent'])
            assert abs(float(b['computed_percent'])-pct)<1e-12 and abs(float(b['computed_minus_reported'])-d)<1e-12;diffs.append(abs(d))
        for r in l:
            count=lengths[int(r['length'])];assert count==int(r['alleles']) and abs(count*100/den-float(r['percent']))<1e-12
        for r in m:
            col=r['motif'].lower();carriers=sum(int(a['count']) for a in rows if int(a[col])>0);copies=sum(int(a['count'])*int(a[col])for a in rows)
            assert carriers==int(r['alleles_with_motif']) and copies==int(r['motif_copies']) and abs(carriers*100/den-float(r['allele_percent']))<1e-12
        warning=any('unassigned' in p.read_text(errors='ignore') for p in out.glob('*') if p.is_file() and 'warning' in p.name.lower())
        assert warning==(den!=total)
        profiles.append(dict(denominator=den,unaccounted=den-total,classes=len(s),lengths=len(l),motifs=len(m),within_printed_rounding=sum(x<=.0050000001 for x in diffs),max_absolute_percent_difference=max(diffs),unallocated_warning=warning))
    result=dict(status='PASS',jar_sha256=JAR,release='5.0.0',external_published_catalog_calls=len(verified),exact_complete_JSON_matches=len(verified),exact_VCF_header_and_data_matches_excluding_date=len(verified),independent_S5_profiles=profiles,scope='Original 5.0.0 executed directly and through the packaged original adapter on the same public Illumina regional reads, plus Java class-frequency arithmetic on the original published allele classes.')
    (root/'STUDY-NATIVE.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('jar',type=Path);a=p.parse_args();main(a.root,a.jar)
