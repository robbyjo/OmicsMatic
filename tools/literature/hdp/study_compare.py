"""Combine independently computed P036 and P146 scientific comparisons into aggregate evidence."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import os

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def read(path,index=None):
    return pd.read_csv(path,sep='\t',index_col=index)


def numerical(a,b):
    a,b=np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    assert a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b))
    return dict(values=int(a.size),finite=int(np.isfinite(a).sum()),max_abs_error=float(np.nanmax(np.abs(a-b))))


def figure_sources(ref):
    publisher=lambda i,ext: ref/f'41588_2023_1545_MOESM{i}_ESM.{ext}'
    figure=read(publisher(10,'txt'));figure.index=figure.Context.str[0]+'['+figure.Mutation+']'+figure.Context.str[2]
    spec=figure.drop(columns=['Mutation','Context'])
    tables=pd.read_excel(publisher(4,'xlsx'),sheet_name=['TableS3_clone_mutBurden','TableS5_Psoralen_signature'])
    s5=tables['TableS5_Psoralen_signature'].set_index('SequenceContext')
    men=pd.read_csv(ref/'PUVA_signature_hdp_component.txt',sep=r'\s+',index_col=0)
    ed=spec['Psoralens'];supp=s5.loc[spec.index,'MutationProbability'];deposited=men.loc[spec.index].iloc[:,0]
    def spectrum(x,y):
        delta=numerical(x,y)
        delta.update(categories_different_at_1e_minus_12=int((abs(x-y)>1e-12).sum()),
                     cosine=float(np.dot(x,y)/np.linalg.norm(x)/np.linalg.norm(y)))
        return delta
    psoralen=spectrum(ed,supp);mendeley=spectrum(ed,deposited);independent=spectrum(supp,deposited)
    assert independent['max_abs_error']<1e-12
    e3=read(publisher(11,'txt'),'CloneID');f2=pd.read_excel(publisher(6,'xlsx'),sheet_name=0).set_index('CloneID')
    t3=tables['TableS3_clone_mutBurden'].set_index('CloneID').rename(columns={'Psoralen':'Psoralens'})
    men=pd.read_csv(ref/'clone_mutation_burden_pruned_maxVAF03.txt',sep='\t',index_col='CloneID').rename(columns={'PUVA':'Psoralens'})
    fields=['TotalSBS_adj','Unassigned','SBS7b','Psoralens','SBS1.5','Unknown.N1','Unknown.N2','SBS2','Unknown.N3','SBS7c','SBS13']
    checks={}
    for name,source in [('Source Data Fig 2a',f2),('Supplementary Table 3',t3),('Mendeley v1',men)]:
        assert source.index.is_unique and e3.index.is_unique
        ids=e3.index.intersection(source.index);check=numerical(e3.loc[ids,fields], source.loc[ids,fields]);
        check.update(published_rows=len(source),matched_clones=len(ids),extra_source_ids=len(source)-len(ids),missing_source_ids=len(e3)-len(ids));checks[name]=check
    ratios={g:float(e3[g].sum()/e3.TotalSBS_adj.sum()) for g in ['SBS7b','SBS7c']}
    return spec,e3,dict(psoralen_ED2_vs_table5=psoralen,psoralen_ED2_vs_mendeley=mendeley,
                        psoralen_table5_vs_mendeley=independent,ED3_clone_burdens=checks,
                        ED3_clone_rows=len(e3),ED3_total_adjusted_burden_weighted_fractions=ratios)


def p146(a):
    src=Path(a.p146_direct);old=read(src/'direct-spectra.tsv','category');nodes=read(src/'direct-nodes.tsv','node')
    cases={}
    for basename,keys,expected in [('category',['category','component'],old),('dp',['dp','component'],nodes)]:
        data=read(a.p146_extract/(basename+'-distributions.tsv'));native=read(a.p146_summary/(basename+'-distributions.tsv'))
        assert data[keys].equals(native[keys]) and np.array_equal(data.valid_draws,native.valid_draws)
        actual=data.pivot(index=keys[0],columns='component',values='mean').loc[expected.index,expected.columns]
        mean=numerical(actual,expected);interval=numerical(data[['mean','lower95','upper95']],native[['mean','lower95','upper95']]);assert max(mean['max_abs_error'],interval['max_abs_error'])<1e-12
        cases[basename]=dict(direct_R_vs_adapter_means=mean,adapter_vs_native_means_and_intervals=interval,
                             valid_draw_counts_equal=True,labels_equal=True)
    spec,e3,fig=figure_sources(a.references)
    assert set(old.index)==set(spec.index)
    old=old.loc[spec.index];cos=(old.T@spec)/np.outer(np.linalg.norm(old,axis=0),np.linalg.norm(spec,axis=0));i,j=linear_sum_assignment(-cos.values)
    matches={cos.index[x]:dict(published=cos.columns[y],cosine=float(cos.iloc[x,y])) for x,y in zip(i,j)}
    branches=read(src/'branches.tsv').branch
    passed=set(e3.index)&set(branches);settings=read(a.p146_extract/'chain-settings.tsv')
    assert len(settings)==20 and (settings.draws==100).all() and (settings.burnin==100000).all() and (settings.space==2000).all()
    assert len(old.columns)==8 and len(spec.columns)==10 and len(passed)==63
    return dict(study_workspace_bytes=97845376,workspace_mutations=103301,patients_in_workspace=16,
                branches_in_workspace=len(branches),study_chains=len(settings),posterior_draws=int(settings.draws.sum()),
                nodes=len(nodes),categories=len(old),extracted_columns=len(old.columns),published_spectra=len(spec.columns),
                direct_and_packaged=cases,public_figure_checks=fig,published_clone_ids_in_workspace=len(passed),
                one_to_one_maximum_total_cosine=matches,comparison_to_full_historical_fit='Different analyzed cohort dimensions and recovered components.')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['references','p036-attribute','p036-direct','p036-sampled','p146-direct','p146-extract','p146-summary','r40','r40-library','jar','out']:
        p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();h=digest(a.jar);p36=json.loads((a.p036_attribute/'P036-COMPARISON.json').read_bytes());assert p36['jar_sha256']==h and p36['status']=='PASS'
    design=read(a.p036_direct/'study-design.tsv').iloc[0]
    code='args<-commandArgs(TRUE); library(hdp); x<-readRDS(args[1]); y<-readRDS(args[2]); stopifnot(length(x)==2,length(y)==2,all(mapply(identical,x,y)));cat(length(slotNames(x[[1]])))'
    env=dict(os.environ,R_LIBS_USER=str(a.r40_library),PATH=str(a.r40.parent)+os.pathsep+os.environ['PATH'])
    run=subprocess.run([str(a.r40),'--vanilla','-e',code,str(a.p036_direct/'direct-chains.rds'),str(a.p036_sampled/'posterior.rds')],env=env,capture_output=True,text=True,check=True)
    p36['bounded_SBS_sampler']=dict(**{k:int(v) for k,v in design.items()},original_and_packaged_chains_identical=True,all_slots_equal_per_chain=int(run.stdout))
    report=dict(schema_version=1,status='PASS',jar_sha256=h,P036=p36,P146=p146(a))
    with a.out.open('x') as file:file.write(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
