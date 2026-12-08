"""Original EHdn merge and case-control analyses of independently classified public human FGF14 alleles."""
import argparse,collections,csv,itertools,json,math,subprocess
from pathlib import Path
from study_profile import D
PY=Path.home()/'.local/opt/omicsmatic/gsa-mixer/2.1.1/bin/python'
def run(args,out):
    with out.open('w')as f:subprocess.run(list(map(str,args)),stdout=f,stderr=subprocess.STDOUT,check=True)
def rank_p(sample_counts,high):
    values={n:sample_counts.get(n,0)for n in high}
    ranked=sorted(values.values());mean={x:(ranked.index(x)+1+len(ranked)-ranked[::-1].index(x))/2 for x in set(ranked)}
    a=sum(high.values());b=len(high)-a;score=sum(mean[values[n]]for n in high if high[n]);z=(score-a*(a+b+1)/2)/math.sqrt(a*b*(a+b+1)/12)
    ranks=[mean[values[n]]for n in high];n_partitions=math.comb(len(ranks),a)
    tail=sum(sum(v)>=score for v in itertools.combinations(ranks,a))
    return math.erfc(z/math.sqrt(2))/2,tail/n_partitions,n_partitions
def read_table(path):
    with path.open()as f:return list(csv.DictReader(f,delimiter='\t'))
def main(root):
    root=root.resolve();hd=json.loads((root/'FGF14-pure-max.json').read_bytes());g={n:x>=50 for n,x in hd.items()}
    assert len(g)==39 and sum(g.values())==4
    modes=('default','mapq60');checked=[];negative={};signals={}
    for name in ('FGF14','ZFHX3'):
        target=root/(name+'-target.bed');target.write_text(f'{name}\t10000\t'+('10152' if name=='FGF14' else '10063')+'\n')
        for mode in modes:
            d=root/'analysis'/name/mode;d.mkdir(exist_ok=True,parents=True);manifest=d/'manifest.tsv'
            manifest.write_text(''.join(f"{n}\t{'case'if is_long else 'control'}\t{root/'profiles'/name/n/(mode+'.str_profile.json')}\n" for n,is_long in sorted(g.items())))
            src={p.parent.name:json.loads(p.read_bytes())for p in (root/'profiles'/name).glob('*/'+mode+'.str_profile.json')}
            merged=d/'merged.multisample_profile.json'
            run([D/'bin/ExpansionHunterDenovo','merge','--manifest',manifest,'--reference',root/'refs'/(name+'.fa'),'--output-prefix',d/'merged'],d/'merge.log')
            if name=='ZFHX3':
                negative[mode]=dict(individuals=len(src),with_any_motif=sum(any(k not in ('Depth','ReadLength') for k in v)for v in src.values()),minimum_depth=min(v['Depth']for v in src.values()),maximum_depth=max(v['Depth']for v in src.values()))
            else:
                signals[mode]={}
                for measure in ('AnchoredIrrCount','IrrPairCount'):
                    signals[mode][measure]={}
                    for lab in (True,False):
                        a=[src[n].get('AAG',{}).get(measure,0)for n in hd if g[n]==lab]
                        signals[mode][measure]['long' if lab else 'short']=dict(donors=len(a),nonzero=sum(x>0 for x in a),min=min(a),max=max(a),sum=sum(a))
            for kind in ('locus','motif','locus-target'):
                op=kind.split('-')[0];output=d/(kind+'.tsv')
                args=[PY,D/'scripts/casecontrol.py',op,'--manifest',manifest,'--multisample-profile',merged,'--output',output,'--test-params','normal']
                if kind=='locus-target':args+=['--target-regions',target]
                if json.loads(merged.read_bytes())['Counts'] is None:
                    assert name=='ZFHX3'
                    try:run(args,d/(kind+'.log'))
                    except subprocess.CalledProcessError:
                        assert "NoneType" in (d/(kind+'.log')).read_text()
                    else:raise AssertionError('The verified original unexpectedly accepted null Counts')
                    repair=json.loads(merged.read_bytes());repair['Counts']={}
                    canon=d/'empty-object-sensitivity.json';canon.write_text(json.dumps(repair))
                    fixed=args.copy();fixed[fixed.index(merged)]=canon
                    sensitivity=d/(kind+'-empty-object.tsv');fixed[fixed.index(output)]=sensitivity
                    run(fixed,d/(kind+'-empty-object.log'));assert read_table(sensitivity)==[]
                    checked.append(dict(locus=name,mode=mode,operation=kind,rows=0,tests=[],original_outcome='No statistic. Source C++ emitted null Counts; unmodified Python raised AttributeError on null.items().',empty_object_sensitivity='Header only with zero result rows when missing Counts is explicitly encoded as an empty object.'))
                    continue
                run(args,d/(kind+'.log'))
                rows=read_table(output);checks=[]
                for row in rows:
                    pairs=[s.rsplit(':',1) for s in row['counts'].split(',') if s]
                    v={n:float(x) for n,x in pairs};p,exact,n_partitions=rank_p(v,g)
                    assert abs(p-float(row['pvalue']))<2e-12
                    assert abs(min(1,p*len(rows))-float(row['bonf_pvalue']))<2e-12
                    item=dict(motif=row['motif'],raw_p=float(row['pvalue']),bonferroni_p=float(row['bonf_pvalue']),independent_rank_p=p,exact_fixed_group_upper_tail_sensitivity=exact,fixed_group_partitions=n_partitions,published_family_reproduced=False)
                    if 'start'in row:item.update(window_start=int(row['start']),window_end=int(row['end']))
                    checks.append(item)
                checked.append(dict(locus=name,mode=mode,operation=kind,rows=len(rows),tests=checks))
    (root/'STUDY-CONTROL.json').write_text(json.dumps(dict(status='PASS',external_assembly_donors=len(g),high_assembly_group=sum(g.values()),short_assembly_group=len(g)-sum(g.values()),threshold_pure_bp=150,original_version='0.9.0',ZFHX3=negative,FGF14=signals,original_case_control_profiles=checked,scope='Measured regional assay on prepared regional-contig coordinates, with source depth estimated over the actual window. Local filters omit interchromosomal, unmapped and boundary-crossing mates. Four donors possess a pure tract at least one read long; labels denote sequence length, not disease. No genome-wide or P179 private case-control inference.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
