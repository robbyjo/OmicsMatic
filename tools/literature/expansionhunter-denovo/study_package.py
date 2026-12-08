"""Validate all public P179 interval operations and external regional EHDN statistics via the packaged Java CLI."""
import argparse, concurrent.futures, csv, hashlib, json, subprocess
from pathlib import Path
from study_control import read_table
JAR='fbf2b792837cf389becf7b17c75092c74feeae8e36e8fda9260db284e60bed0f'
def main(root,jar):
    root=root.resolve();jar=jar.resolve();assert hashlib.sha256(jar.read_bytes()).hexdigest()==JAR
    dst=root/'native';dst.mkdir(exist_ok=True)
    def job(op,args,out,expected=0):
        log=out.parent/(out.name+'.log');out.parent.mkdir(exist_ok=True,parents=True)
        if not out.exists() or expected!=0:
            with log.open('w')as f:cmd=subprocess.run(list(map(str,['java','-Xmx450m','-jar',jar,'expansionhunter-denovo',op,*args,'--out',out])),stdout=f,stderr=subprocess.STDOUT)
            assert cmd.returncode==expected,(op,cmd.returncode,log)
    interval=[]
    for mode in ('as_printed','one_based_closed'):
        inp=root/mode;out=dst/mode
        job('intersect-ibd',['--candidates',inp/'candidates.tsv','--segments',inp/'segments.bed'],out)
        summary=read_table(out/'summary.tsv')[0];assert list(map(int,summary.values()))==[1,5,1,5]
        obs=read_table(out/'overlaps.tsv');cmp=read_table(inp/'candidates.tsv')[0];beds=[l.split('\t')for l in (inp/'segments.bed').read_text().splitlines()]
        assert len(obs)==5
        for r,bed in zip(obs,beds):
            assert all(r[k]==v for k,v in cmp.items());assert [r['segment_start'],r['segment_end'],r['segment_label']]==bed[1:]
            assert int(r['overlap_bases'])==int(cmp['end'])-int(cmp['start'])
        interval.append(dict(mode=mode,candidates=1,segments=5,matched=5,overlap_bases=int(obs[0]['overlap_bases'])))
    totals=[];full_profile=[]
    for name in ('FGF14','ZFHX3'):
        inds=sorted((root/'profiles'/name).iterdir());ref=root/'refs'/(name+'.fa')
        for mode in ('default','mapq60'):
            directly=root/'analysis'/name/mode;manifest=directly/'manifest.tsv';merged=directly/'merged.multisample_profile.json'
            merged_out=dst/(name+'-'+mode+'-merge')
            job('original-merge',['--reference',ref,'--manifest',manifest],merged_out)
            assert json.loads((merged_out/'original/cohort.multisample_profile.json').read_bytes())==json.loads(merged.read_bytes())
            for variant in ('locus','motif','locus-target'):
                op='case-control-'+variant.split('-')[0]
                out=dst/(name+'-'+mode+'-'+variant);args=['--manifest',manifest,'--multisample-profile',merged]
                if variant=='locus-target':args+=['--target-regions',root/(name+'-target.bed')]
                blank=name=='ZFHX3'
                job(op,args,out,3 if blank else 0)
                if blank:
                    log=(out.parent/(out.name+'.log')).read_text();msgs=' '.join(p.read_text()for p in out.glob('*')if p.is_file()and ('WARNING'in p.name or 'STATUS'in p.name))
                    assert 'null'in (log+msgs).lower() or 'no read'in (log+msgs).lower()
                    fix=directly/'empty-object-sensitivity.json';args[args.index(merged)]=fix
                    out=dst/(name+'-'+mode+'-'+variant+'-empty-sensitivity');job(op,args,out)
                    orig=directly/(variant+'-empty-object.tsv')
                else:orig=directly/(variant+'.tsv')
                actual=read_table(out/'results.tsv');truth=read_table(orig);assert len(actual)==len(truth)
                error=0
                for a,b in zip(actual,truth):
                    assert set(a)==set(b)
                    for col in a:
                        if col in ('pvalue','bonf_pvalue'):
                            delta=abs(float(a[col])-float(b[col]));assert delta<1e-12;error=max(error,delta)
                        elif col=='counts':
                            get=lambda t:{k:float(v) for k,v in (w.rsplit(':',1)for w in t.split(',')if w)}
                            assert get(a[col])==get(b[col])
                        else:assert a[col]==b[col]
                totals.append(dict(name=name,mode=mode,operation=variant,rows=len(truth),maximum_statistic_difference=error,native_null_source_skip3=blank))
            def profile(ind):
                out=dst/'profiles'/name/mode/ind.name;args=['--reads',ind/'window.bam','--reference',ref]
                if mode=='mapq60':args+=['--max-irr-mapq','60']
                job('original-profile',args,out)
                for suffix in ('str_profile.json','locus.tsv','motif.tsv'):
                    assert (ind/(mode+'.'+suffix)).read_bytes()==(out/'original'/('sample.'+suffix)).read_bytes()
                return 1
            with concurrent.futures.ThreadPoolExecutor(max_workers=5)as pool:count=sum(pool.map(profile,inds))
            full_profile.append(dict(name=name,mode=mode,individuals=count,identical_original_outputs=3*count))
    (root/'STUDY-NATIVE.json').write_text(json.dumps(dict(status='PASS',jar_sha256=JAR,source_profile_comparisons=full_profile,original_merges=4,cohort_comparisons=totals,source_duplicate_intersections=interval,scope='Actual public study intervals and original source outputs on independently classified human data. Clinical case/control profiles were unavailable.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('jar',type=Path);a=p.parse_args();main(a.root,a.jar)
