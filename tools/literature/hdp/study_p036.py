"""Audit P036 signatures and compare conditional attribution with the released mutation table."""
import argparse
import ast
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
from openpyxl import load_workbook
import pandas as pd


def frame(sheet):
    rows = iter(sheet.values)
    hdr = list(next(rows))
    hdr[0] = 'key'
    return pd.DataFrame(rows,columns=hdr).dropna(subset=['key']).set_index('key')


def oracle(notebook):
    # Execute only the named, source-pinned pure function; never execute a notebook cell or shell command.
    assert sha256(notebook.read_bytes()).hexdigest()=='8747760d637bb53664977aa6f6843a74c9a79a8cc05196ef366b5e545d221ec4'
    cells = json.loads(notebook.read_bytes())['cells']
    code = ''.join(cells[18]['source'])
    tree = ast.parse(code.split('processesf =')[0]); funcs = [o for o in tree.body if isinstance(o,ast.FunctionDef)]
    assert len(funcs)==1 and funcs[0].name=='ML_assignment_dictionary'
    scope = {'defaultdict':defaultdict}
    exec(compile(ast.Module(body=funcs,type_ignores=[]),'<published ML_assignment_dictionary>','exec'),scope)
    return scope['ML_assignment_dictionary']


def prepare(args):
    out = args.out
    out.mkdir(mode=0o700,parents=False,exist_ok=False)
    wb = load_workbook(args.workbook,read_only=True,data_only=True)
    method = oracle(args.notebook)
    shapes = {}
    for cl,ns,nc,nj in [('SBS',168,96,16),('ID',168,83,7),('DBS',91,78,6)]:
        prof = frame(next(s for s in wb if cl+' processes' in s.title)).astype(float)
        exposure = frame(next(s for s in wb if cl+' exposures' in s.title)).drop(columns=['TISSUE','Patient']).astype(float)
        exposure.index = [s.replace('.','_') for s in exposure.index]
        assert prof.shape==(nc,nj) and exposure.shape==(ns,nj) and list(prof)==list(exposure)
        shapes[cl] = dict(samples=ns,categories=nc,signatures=nj,
                          profile_column_sum_range=[float(prof.sum().min()),float(prof.sum().max())],
                          exposure_row_sum_range=[float(exposure.sum(axis=1).min()),float(exposure.sum(axis=1).max())])
        if cl=='SBS':
            W,H = prof,exposure
    W.to_csv(out/'profiles.tsv',sep='\t',index_label='category');H.to_csv(out/'exposures.tsv',sep='\t',index_label='sample')
    attribution = method(W.copy(), H.T.copy())
    comp = str.maketrans('ACGT','TGCA')
    def canonical(context):
        if context in W.index:
            return context
        if len(context)!=7:
            raise ValueError('Invalid SBS96 context')
        return context[6].translate(comp)+'['+context[2].translate(comp)+'>'+context[4].translate(comp)+']'+context[0].translate(comp)
    rows = iter(wb['Supplementary Table 3'].values)
    hdr = next(rows)
    pos = {s:hdr.index(s) for s in ['SAMPLE','VARIANT_CLASS','TYPE']+list(W)}
    row_types, unavailable, matched_types = Counter(),Counter(),Counter()
    observed = Counter(); reverse = 0; n_values = 0; max_error = 0.; failures = 0
    with gzip.open(out/'reported.tsv.gz','wt') as fp:
        writer = csv.writer(fp,delimiter='\t',lineterminator='\n');writer.writerow(['sample','category']+list(W))
        for row in rows:
            typ=row[pos['TYPE']]; row_types[typ]+=1
            values = [float(row[pos[s]]) if row[pos[s]] not in (None,'','NA','NaN','nan') else np.nan for s in W]
            count = int(np.count_nonzero(np.isfinite(values)))
            if count==0:
                unavailable[typ]+=1;continue
            assert count==len(W.columns)
            sample,context=row[pos['SAMPLE']],row[pos['VARIANT_CLASS']]
            can=canonical(context);reverse+=int(can!=context)
            src=attribution[sample][context]
            err=np.abs(np.asarray(values)-np.array([src[s] for s in W]))
            max_error=max(max_error,float(err.max()));failures+=int((err>1e-9).sum());n_values+=count
            observed[(sample,can)]+=1;matched_types[typ]+=1;writer.writerow([sample,can]+values)
    wb.close()
    report=dict(assays=shapes,source_rows=sum(row_types.values()),row_types=dict(row_types),
                rows_with_reported_values=dict(matched_types),rows_without_reported_values=dict(unavailable),
                distinct_observed_sample_contexts=len(observed),reverse_complement_observations=reverse,
                published_values=n_values,original_notebook_max_abs_error=max_error,
                original_notebook_errors_above_1e_minus_9=failures)
    (out/'source-comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))


def compare(args):
    d=args.prepared
    call=subprocess.run([args.java,'-jar',str(args.jar),'hdp','attribute','--profiles',str(d/'profiles.tsv'),
                         '--exposures',str(d/'exposures.tsv'),'--out',str(args.out)],capture_output=True,text=True)
    if call.returncode:
        raise RuntimeError(call.stderr[-2500:])
    src=pd.read_csv(d/'profiles.tsv',sep='\t',index_col=0); exposures=pd.read_csv(d/'exposures.tsv',sep='\t',index_col=0)
    expected=oracle(args.notebook)(src.copy(),exposures.T.copy())
    paths=list(args.out.rglob('probabilities.tsv'));assert len(paths)==1
    native=pd.read_csv(paths[0],sep='\t',index_col=[0,1]);assert native.index.is_unique
    assert set(native.columns)==set(src.columns) and set(native.index)=={(s,c) for s in exposures.index for c in src.index}
    keys=list(native.index);values=native[list(src.columns)].to_numpy()
    correct=np.asarray([[expected[s][c][k] for k in src] for s,c in keys]);assert np.all(np.isfinite(values))
    max_error=float(np.max(np.abs(correct-values)));assert max_error<1e-12
    n=0;max_pub=0.;bad=0;conditional_max=0.;conditional_bad=0
    evidence=[]
    for batch in pd.read_csv(d/'reported.tsv.gz',sep='\t',chunksize=10000,index_col=[0,1]):
        actual=native.loc[batch.index,src.columns].to_numpy();reported=batch[src.columns].to_numpy();diff=np.abs(actual-reported)
        assert np.all(np.isfinite(diff));n+=diff.size;bad+=int((diff>1e-9).sum());max_pub=max(max_pub,float(diff.max()))
        sums=reported.sum(axis=1);assert np.all((sums>0)&(sums<1))
        cond=np.abs(actual-reported/sums[:,None]);conditional_max=max(conditional_max,float(cond.max()));conditional_bad+=int((cond>1e-9).sum())
        evidence.append(batch)
    all_rows=pd.concat(evidence);unique=all_rows.groupby(level=[0,1],sort=False).first()
    # Fit the missing component using only one sample for each category, chosen by its published
    # missing exposure fraction. All other sample/context pairs remain independent holdouts.
    released_mass=unique.sum(axis=1).to_numpy()
    sample_names=unique.index.get_level_values(0);categories=unique.index.get_level_values(1)
    exposure_values=exposures.loc[sample_names,src.columns].to_numpy();profile_values=src.loc[categories].to_numpy()
    totals=(exposure_values*profile_values).sum(axis=1);unassigned=1-exposure_values.sum(axis=1);assert np.all(unassigned>0)
    inferred=totals*(1/released_mass-1)/unassigned
    fit=pd.DataFrame(dict(estimate=inferred,residual=unassigned),index=unique.index).reset_index()
    fit=fit.sort_values(['residual','sample'],ascending=[False,True]).drop_duplicates('category').set_index('category')
    assert len(fit)==96 and np.all(fit.estimate>=0) and abs(fit.estimate.sum()-1)<1e-10
    augmented_profiles=src.assign(Unassigned=fit.estimate);augmented_exposures=exposures.assign(Unassigned=1-exposures.sum(axis=1))
    augmented_profiles.to_csv(args.out/'profiles-with-inferred-unassigned.tsv',sep='\t')
    augmented_exposures.to_csv(args.out/'exposures-with-unassigned.tsv',sep='\t')
    extra=args.out/'augmented'
    subprocess.run([args.java,'-jar',str(args.jar),'hdp','attribute','--profiles',str(args.out/'profiles-with-inferred-unassigned.tsv'),
                    '--exposures',str(args.out/'exposures-with-unassigned.tsv'),'--out',str(extra)],check=True,capture_output=True)
    augmented=pd.read_csv(extra/'probabilities.tsv',sep='\t',index_col=[0,1]);actual=augmented.loc[all_rows.index,src.columns].to_numpy()
    errors=np.abs(actual-all_rows[src.columns].to_numpy());holdout=fit['sample'].loc[all_rows.index.get_level_values(1)].to_numpy()!=all_rows.index.get_level_values(0)
    held=errors[holdout];assert np.isfinite(held).all() and held.max()<1e-9 and conditional_bad==0
    result=json.loads((d/'source-comparison.json').read_bytes());assert n==result['published_values']
    result.update(status='PASS',jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),
                  native_exit=0,all_sample_category_combinations=len(keys),original_vs_native_values=int(correct.size),
                  original_vs_native_max_abs_error=max_error,native_vs_published_max_abs_error=max_pub,
                  native_vs_published_values_above_1e_minus_9=bad,
                  published_named_probability_mass_range=[float(released_mass.min()),float(released_mass.max())],
                  conditional_on_named_components=dict(values=n,max_abs_error=conditional_max,above_1e_minus_9=conditional_bad),
                  inferred_unassigned=dict(categories=len(fit),profile_sum=float(fit.estimate.sum()),fit_sample_context_pairs=len(fit),
                     held_out_sample_context_pairs=len(unique)-len(fit),held_out_rows=int(holdout.sum()),held_out_raw_values=int(held.size),
                     held_out_max_abs_error=float(held.max()),all_raw_rows_max_abs_error=float(errors.max()),
                     method='One published sample per category, prioritized by largest unassigned exposure. All other sample/category pairs held out.'))
    (args.out/'P036-COMPARISON.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('prepare');a.add_argument('--workbook',type=Path,required=True)
    b=sub.add_parser('compare');b.add_argument('--jar',type=Path,required=True);b.add_argument('--java',default='java')
    b.add_argument('--prepared',type=Path,required=True)
    for s in [a,b]:
        s.add_argument('--out',type=Path,required=True);s.add_argument('--notebook',type=Path,required=True)
    args=p.parse_args();(prepare if args.mode=='prepare' else compare)(args)
