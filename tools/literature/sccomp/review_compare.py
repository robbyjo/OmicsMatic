"""Compare packaged sccomp predictions to actual Stan and independently calculated summaries."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def keyed(path, keys, fields):
    result={}
    for r in rows(path):
        k=tuple(r[s] for s in keys)
        assert k not in result, (path,k)
        result[k]=[float(r[s]) for s in fields]
    return result


def compare(got, ref, tolerance):
    assert got.keys()==ref.keys(), (len(got),len(ref))
    max_abs=0; total=0
    for key in got:
        a,b=got[key],ref[key]
        assert len(a)==len(b)
        for x,y in zip(a,b):
            assert math.isfinite(x) and math.isfinite(y)
            d=abs(x-y)
            max_abs=max(d,max_abs);total+=1
            assert d<=tolerance,(key,x,y,d,tolerance)
    return dict(values=total,max_abs_delta=max_abs,tolerance=tolerance)


def empirical(coefficients, design):
    cells=collections.defaultdict(lambda:collections.defaultdict(dict))
    for r in rows(coefficients):
        cells[r['chain'],r['draw']][r['cell_group']][r['parameter']]=float(r['beta'])
    result={}
    for r in rows(design):
        design_row={k:float(x) for k,x in r.items() if k!='sample'}
        for (chain,draw),gs in cells.items():
            a={g:math.fsum(x*terms[k] for k,x in design_row.items()) for g,terms in gs.items()}
            m=max(a.values());w={g:math.exp(v-m) for g,v in a.items()};ss=math.fsum(w.values())
            for g,v in w.items():result[r['sample'],g,chain,draw]=[v/ss]
    return result


def quantile(x,q):
    h=(len(x)-1)*q
    lo=int(h);f=h-lo
    return (1-f)*x[lo]+f*x[math.ceil(h)]


def summarize(ref):
    groups=collections.defaultdict(list)
    for (sample,group,chain,draw),p in ref.items():groups[sample,group].append(p[0])
    return {k:[math.fsum(v)/len(v),quantile(sorted(v),.025),quantile(sorted(v),.975)] for k,v in groups.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('jar',type=Path);p.add_argument('sha256');p.add_argument('--existing',action='store_true')
    p.add_argument('--explicit-single-chain',action='store_true',help='Use an explicitly supplied single chain label to repeat the earlier package qualification')
    a=p.parse_args();r=a.root.resolve();jar=a.jar.resolve()
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==a.sha256
    output=r/('packaged' if a.explicit_single_chain else 'qualified');output.mkdir(exist_ok=True)
    profiles={};stages={};designs=['full','intercept','all-draws']
    key=['sample','cell_group'];drawkey=key+['chain','draw'];sumfields=['proportion_mean','proportion_lower','proportion_upper']
    for cohort in ['primary','all-cells','pbmc']:
        d=r/'derived'/cohort
        if cohort=='pbmc' and a.explicit_single_chain:
            # The single original generated-quantities job has IDs for 40 draws
            # and an empty chain column. Label that namespace identically on both sides.
            for f in ('coefficients','predictions'):
                src=list(rows(d/(f+'.tsv')))
                assert {row['chain'] for row in src}=={''} and len({row['draw'] for row in src})==40
                with (d/(f+'-single-chain.tsv')).open('w') as h:
                    w=csv.DictWriter(h,fieldnames=list(src[0]),delimiter='\t',lineterminator='\n');w.writeheader()
                    for row in src:w.writerow(dict(row,chain='1'))
        for mode in (designs if cohort!='pbmc' else ['full']):
            name=cohort+'-'+mode; out=output/(name+'-single-chain' if cohort=='pbmc' and a.explicit_single_chain else name)
            coeff=d/(('coefficients-single-chain.tsv' if a.explicit_single_chain else 'coefficients.tsv') if cohort=='pbmc' else 'coefficients.tsv.gz' if mode=='all-draws' else 'coefficients-source-selected.tsv.gz')
            design=d/('intercept-design.tsv' if mode=='intercept' else 'design.tsv')
            obs=r/'derived'/('input-counts.tsv' if cohort=='primary' else 'all-cells.tsv')
            if not a.existing or not out.exists():
                cmd=['java','-Xmx768m','-jar',str(jar),'sccomp','predict','--coefficients',str(coeff),'--design',str(design),'--draw-output','true','--out',str(out)]
                if cohort!='pbmc':cmd+=['--observed',str(obs)]
                proc=subprocess.run(cmd,capture_output=True,text=True)
                (r/'work'/(name+'-java.log')).write_text(proc.stdout+proc.stderr)
                assert proc.returncode==0,(name,proc.stderr)
            if cohort=='pbmc' and not a.explicit_single_chain:
                assert 'unlabelled namespace' in (out/'WARNINGS.md').read_text()
            draws=keyed(out/'prediction-draws.tsv',drawkey,['proportion'])
            pred=keyed(out/'predictions.tsv',key,sumfields)
            ref=empirical(coeff,design); ref_summary=summarize(ref)
            result=dict(checked_draws=compare(draws,ref,2e-14),independent_summary=compare(pred,ref_summary,2e-14))
            if cohort=='pbmc' or mode!='all-draws':
                stan=keyed(d/(('predictions-single-chain.tsv' if a.explicit_single_chain else 'predictions.tsv') if cohort=='pbmc' else mode+'-stan.tsv.gz'),drawkey,['proportion'])
                result['source_stan_draws']=compare(draws,stan,7e-6)
            if cohort!='pbmc':
                counts=keyed(obs,key,['count'])
                total=collections.Counter()
                for (s,g),v in counts.items():total[s]+=v[0]
                res=keyed(out/'residuals.tsv',key,['residuals','exposure'])
                independent={k:[v[0]/total[k[0]]-ref_summary[k][0],total[k[0]]] for k,v in counts.items()}
                result['independent_residual_and_exposure']=compare(res,independent,2e-14)
                if mode!='all-draws':
                    source=keyed(d/(mode+'-source.tsv'),key,sumfields)
                    result['original_predict_summary']=compare(pred,source,7e-6)
                if mode=='full':
                    source=keyed(d/'residual-source.tsv',key,['residuals','exposure'])
                    result['original_residual_and_exposure']=compare(res,source,7e-6)
                stages[cohort,mode]=pred
            profiles[name]=result
    sensitivity={}
    for name,one,two in [('including_enrichment_sorted_cells',('primary','full'),('all-cells','full')),
                         ('including_both_chains_primary',('primary','full'),('primary','all-draws')),
                         ('including_both_chains_all_cells',('all-cells','full'),('all-cells','all-draws'))]:
        x=stages[one];y=stages[two]
        sensitivity[name]=dict(cells=len(x),max_difference_in_mean_fraction=max(abs(x[k][0]-y[k][0]) for k in x))
    changes={}
    for cohort in ('primary','all-cells'):
        pred=stages[cohort,'full']; visits=collections.defaultdict(list)
        for (sample,group),v in pred.items():visits[group,sample.split('_')[0]].append(v[0])
        effects={g:max(visits[g,'Post'])-max(visits[g,'Pre']) for g,_ in visits}
        assert all(max(vals)-min(vals)<1e-12 for vals in visits.values())
        changes[cohort]=dict(group_count=len(effects),largest_mean_increase_percentage_points=100*max(effects.values()),
            largest_mean_decrease_percentage_points=100*min(effects.values()),groups_with_positive_mean_change=sum(v>0 for v in effects.values()))
    diagnostics={c:next(rows(r/'derived'/c/'diagnostics.tsv')) for c in ['primary','all-cells']}
    receipt=dict(status='PASS',jar_sha256=a.sha256,profiles=profiles,real_hmc_diagnostics=diagnostics,sensitivities=sensitivity,time_contrasts=changes,single_pbmc_generated_chain='explicit label 1' if a.explicit_single_chain else 'blank source label preserved and warned',
        numbers_from_direct_original_draws=sum(v.get('source_stan_draws',{}).get('values',0) for v in profiles.values()),
        scope='Independent original fit on the 2018 melanoma cells, original 2.0.0 time design, source-selected first-chain predictions, explicit both-chain sensitivity and original fresh paired human PBMC model with 9 design coefficients.')
    (r/('REVIEW-INITIAL.json' if a.explicit_single_chain else 'REVIEW-COMPARISON.json')).write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if k not in ['profiles','scope']}))


if __name__=='__main__':
    main()
