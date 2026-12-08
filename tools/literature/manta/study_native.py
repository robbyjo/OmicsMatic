"""Replay all real P089 AF and coordinate tables through the checksum-verified Java entry points."""
import argparse,collections,csv,hashlib,json,math,subprocess
from pathlib import Path
from study_intake import PROJECT
from study_published import table,tsv
def run(jar,verb,dest,args):
    p=subprocess.run(['java','-jar',str(jar),'manta',verb,*map(str,args),'--out',str(dest)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    (dest.parent/(dest.name+'.log')).write_text(p.stdout)
    if p.returncode:raise RuntimeError(p.stdout)
def main(root,jar,run_name):
    assert run_name and all(c.isalnum() or c in ('-','_') for c in run_name)
    stage=root/run_name;stage.mkdir(exist_ok=False)
    work=root/'p089';repository=root/'refs/watch'/PROJECT
    counts={};oracle=json.loads((root/'STUDY-PUBLISHED.json').read_text());refs=json.loads((root/'STUDY-REFERENCES.json').read_text())
    for label,src in [('authors',repository/'Allele_frequency/SV_read_count.txt'),('workbook',work/'Figure1-deposited.tsv')]:
        dest=stage/label
        run(jar,'read-frequency',dest,['--input',src,'--support-column','All_Junction_Supporting_Reads','--ref-a-column','RefRead_geneA','--ref-b-column','RefRead_geneB','--reported-column','fraction'])
        with src.open() as f:r=list(csv.reader(f,delimiter='\t'))
        inputs=[dict(zip(r[0][:7],v))for v in r[1:]]
        outputs=table(dest/'results.tsv')
        assert len(inputs)==len(outputs)
        maxdiff=maxerr=0.
        for source,row in zip(inputs,outputs):
            assert all(row[k]==v for k,v in source.items())
            j,a,b=map(int,(source['All_Junction_Supporting_Reads'],source['RefRead_geneA'],source['RefRead_geneB']))
            expected=(2*j)/(2*j+a+b);diff=expected-float(source['fraction'])
            assert row['frequency_status']=='ESTIMATED'
            maxdiff=max(maxdiff,abs(diff))
            maxerr=max(maxerr,abs(expected-float(row['computed_af'])),abs(diff-float(row['computed_minus_reported'])))
        assert maxerr<3e-16
        counts[label]=dict(rows=len(inputs),all_original_fields_unchanged=True,max_abs_difference_versus_reported_rounded_AF=maxdiff,max_absolute_error_versus_independent_unrounded_math=maxerr,zero_junction_with_nonzero_coverage=sum(int(v['All_Junction_Supporting_Reads'])==0 for v in inputs))
    src=repository/'Circles/BCL2_MYC.bedpe';bed=table(src)
    targets={n:work/(n+'.bed') for n in oracle['region_reviews']}
    targets['ensembl-release-110']=root/'refs/Ensembl-110-BCL2-MYC-gene-bodies.bed'
    geom={}
    for label,path in targets.items():
        dest=stage/label
        run(jar,'review-bedpe',dest,['--input',src,'--targets',path])
        intervals=[v.rstrip('\n').split('\t')for v in path.open() if v.strip()];expected=[]
        for idx,r in enumerate(bed,1):
            for chrom,s,e,name in intervals:
                ends=[k for k in ('A','B') if r['CHROM_'+k]==chrom and int(r['START_'+k])<int(e) and int(r['END_'+k])>int(s)]
                if ends:expected.append((str(idx),r['ID'],name,chrom,s,e,'both' if len(ends)==2 else ('end1' if ends[0]=='A' else 'end2')))
        allrows=table(dest/'evidence.tsv');actual=table(dest/'matches.tsv')
        def tup(r):return tuple(r[k] for k in ('row','id','target','chrom','start0','end0','hit'))
        assert sorted(expected)==sorted(map(tup,actual)) and len(allrows)==18
        if label in oracle['region_reviews']:
            assert sorted(expected)==sorted(tup(r) for r in table(work/(label+'-expected.tsv')))
        marked=collections.Counter(int(r[0]) for r in expected)
        for idx,(a,original) in enumerate(zip(allrows,bed),1):
            assert a['row']==str(idx) and a['id']==original['ID'] and int(a['target_count'])==marked[idx]
            assert all(a[k.lower()]==original[k] for k in ['CHROM_A','START_A','END_A','CHROM_B','START_B','END_B'])
        assert table(dest/'candidates.bedpe')==[r for i,r in enumerate(bed,1) if i in marked]
        summary=table(dest/'summary.tsv')[0]
        assert tuple(map(int,[summary[k]for k in ('input_rows','selected','outside','target_intervals')]))==(18,len(marked),18-len(marked),len(intervals))
        geom[label]=dict(submitted=18,selected=len(marked),outside=18-len(marked),targets=len(intervals),matched_targets=len(expected),target_ends=dict(collections.Counter(r[-1] for r in expected)),all_fields_checked=True)
    receipt=dict(status='PASS',jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),frequency=counts,coordinate_review=geom,reference_gene_build=refs['objects'][0]['generation'],limitations='These are the authors’ released coordinate pairs and measured count tables. Study raw WGS, original Manta VCFs and individual IGV judgements were unavailable.')
    (root/'STUDY-NATIVE.json').write_text(json.dumps(receipt,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--jar',type=Path,required=True);p.add_argument('--run-name',default='native');a=p.parse_args();main(a.root,a.jar,a.run_name)
