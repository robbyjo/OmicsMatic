"""Extract the two papers' VEST4 data on the authorized study host and independently replay their reported results."""
import argparse
import collections
import csv
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bayesdel"))
from study_extract import sheet,tsv
import numpy as np
import pandas as pd
from scipy import stats

def save(path,d):
    path.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")

def raw_frame(book,no):
    s=sheet(book,no);next(s);h=next(s)
    return pd.DataFrame(s).rename(columns=h)

def assess(f):
    t=f.groupby(["cohort","subject_id"],as_index=False).score.max().dropna(subset=["score"]).sort_values("score",ascending=False)
    x=t.score.to_numpy();positive=(t.cohort=="SDD").to_numpy().astype(int);P=int(positive.sum());N=len(t)-P
    ends=np.r_[np.where(np.diff(x)!=0)[0],len(x)-1];found=np.cumsum(positive)[ends];prior=np.r_[0,found[:-1]];prec=found/(ends+1)
    overlap=np.where((prior<2982)&(found>=2982))[0];assert len(overlap)==1
    j=int(overlap[0]);fp_at_boundary=int(ends[j]+1-found[j]);adjusted=prec.copy();adjusted[j]=2982/(2982+fp_at_boundary)
    return dict(paper_capped_precision_AP=float(((np.minimum(found,2982)-np.minimum(prior,2982))*adjusted).sum()/2982),
              cap_boundary=dict(score=float(x[ends[j]]),previous_true_positives=int(prior[j]),previous_false_positives=int(ends[j-1]+1-prior[j]) if j else 0,
                                true_positives=int(found[j]),false_positives=fp_at_boundary),rows=len(f),finite_observations=int(f.score.notna().sum()),subjects=len(t),positive_subjects=P,negative_subjects=N,tie_blocks=len(ends),
              AP=float(((found-prior)*prec).sum()/P),AUROC=float((stats.rankdata(x)[positive==1].sum()-P*(P+1)/2)/(P*N)),
              AP_at_2982=float(((np.minimum(found,2982)-np.minimum(prior,2982))*prec).sum()/2982))

def p103(out,book):
    folder=out/"P103";folder.mkdir(exist_ok=True)
    s1=list(sheet(book,2));model=[r for r in s1 if r.get("A","").lower()=="vest4"];assert len(model)==1
    model=model[0];table=raw_frame(book,6)
    fields=["chrom","pos","ref","alt","gene","protein","mutant","subject_id","cohort","ap_test_set","VEST4"]
    f=table[fields].rename(columns={"VEST4":"score"}).copy();f.score=pd.to_numeric(f.score,errors="raise")
    f["pos"]=pd.to_numeric(f.pos,errors="raise"); keys=["chrom","pos","ref","alt"]
    assert set(f.cohort)=={"SDD","control"} and len(f)==26658
    du=f[keys+["score"]].drop_duplicates();du.to_csv(folder/"allele-scores.tsv",sep="\t",index=False,na_rep="NA")
    g=raw_frame(book,3);dd=set(g.loc[g.ddg2p=="1","gene"]);known=set(g.loc[g.dev_disorder_known=="1","gene"])
    case=f.cohort=="SDD";control=~case;flag=f.ap_test_set=="1";assert np.array_equal(flag[case],f.gene.isin(known)[case])
    a=f.loc[case&flag,"subject_id"].unique();b=f.loc[case&f.gene.isin(dd),"subject_id"].unique()
    profiles={"all_cases":f,"flagged_variants":f[flag],"all_observations_from_flagged_cases":f[control|f.subject_id.isin(a)],
             "ddg2p_variants":f[control|f.gene.isin(dd)],"all_observations_from_ddg2p_cases":f[control|f.subject_id.isin(b)]}
    ids={v:str(i+1) for i,v in enumerate(sorted(f.subject_id.unique()))};metrics={}
    for key,q in profiles.items():
        metric=assess(q);target=float(model["C" if key=="all_cases" else "B"]);metric.update(published=target,full_tie_difference=metric["AP_at_2982"]-target,paper_cap_difference=metric["paper_capped_precision_AP"]-target);metrics[key]=metric
        pd.DataFrame(dict(unit=q.subject_id.map(ids),label=(q.cohort=="SDD").astype(int),score=q.score)).to_csv(folder/("benchmark-"+key+".tsv"),sep="\t",index=False,na_rep="NA")
    unique_scores=du.groupby(keys,dropna=False).score.nunique()
    mult=unique_scores[unique_scores>1].index
    multi=f.set_index(keys).loc[mult].reset_index().dropna(subset=["score"])
    ambiguous=(f.dropna(subset=["score"]).set_index(keys).loc[mult].reset_index().groupby(keys).score.apply(lambda rows:";".join(format(v,".12g") for v in sorted(set(rows)))))
    ambiguous.rename("scores").to_csv(folder/"ambiguous-alleles.tsv",sep="\t")
    with_conflict=int((multi.groupby(keys+["protein","mutant"],dropna=False).score.nunique()>1).sum())
    traits=multi.groupby(keys,dropna=False)
    spread=traits.score.max()-traits.score.min()
    within_person=multi.groupby(keys+["cohort","subject_id"],dropna=False).score.nunique()
    subjects=multi[["cohort","subject_id"]].drop_duplicates()
    numbers=traits.score.nunique().value_counts().to_dict()
    result=dict(status="PASS",largest_score_disagreement_within_allele=float(spread.max()),alleles_with_disagreement_exceeding_point_one=int((spread>0.1).sum()),numbers_of_scores_per_ambiguous_allele={str(k):int(v) for k,v in numbers.items()},affected_subjects=len(subjects),same_subject_and_allele_groups_with_multiple_scores=int((within_person>1).sum()),alleles_with_multiple_protein_names_among_conflicts=int((traits.protein.nunique()>1).sum()),
             alleles_with_multiple_mutant_labels_among_conflicts=int((traits.mutant.nunique()>1).sum()),
             allele_protein_mutant_groups_with_multiple_scores=with_conflict,observations=len(f),distinct_alleles=len(f[keys].drop_duplicates()),distinct_alleles_with_scores=int((unique_scores>0).sum()),
             distinct_alleles_with_multiple_nonmissing_scores=int((unique_scores>1).sum()),missing_observations=int(f.score.isna().sum()),
             source_disorder_genes=len(known),DDG2P_genes=len(dd),eligible_flagged_cases=len(a),eligible_DDG2P_cases=len(b),profiles=metrics,
             S1_other_reported_metrics={name:float(model[k]) for k,name in zip("DEFGHIJ",["mean_DMS_Spearman","mean_ClinVar_2019_protein_AUC","mean_ClinVar_2020_protein_AUC","UKBB_fraction_at_50pct_diagnosed_cases_de_novo","UKBB_fraction_at_100pct_diagnosed_cases_de_novo","UKBB_fraction_at_50pct_diagnosed_cases_all_variants","UKBB_fraction_at_100pct_diagnosed_cases_all_variants"])})
    assert abs(metrics["all_cases"]["paper_cap_difference"])<5e-10
    save(out/"STUDY-P103-RANK.json",result)
    rows=list(sheet(book,5));summary={};pairs=[];counts=[]
    for phenotype in ["death","onset"]:
        values={};errors=[]
        for r in rows:
            if r.get("B")!=phenotype:continue
            m=r["A"];a,b,c,d=[int(r[k]) for k in "CDEF"];odds=a*d/(b*c);se=math.sqrt(sum(1/v for v in [a,b,c,d]))
            values[m]=(math.log(odds),se);errors.append(abs(odds-float(r["G"])))
            counts.append(dict(phenotype=phenotype,model=m,a=a,b=b,c=c,d=d))
        label=next(k for k in values if k.lower()=="vest4");n=next(i for i,x in enumerate(rows) if x.get("A")==phenotype.title()+" P-Values")
        header={m:k for k,m in rows[n+1].items() if k!="A"}; mats=rows[n+2:n+2+len(header)]
        byname={r["A"]:r for r in mats}; assert set(header)==set(byname)
        for left in header:
            for right in header:
                if label not in (left,right): continue
                k,s=values[left];q,t=values[right];z=(k-q)/math.hypot(s,t);orig=float(byname[left][header[right]])
                pairs.append(dict(phenotype=phenotype,model=left,other=right,published=orig,stable_p=math.erfc(abs(z)/math.sqrt(2)),literal_p=2*(1-stats.norm.cdf(abs(z)))))
        own=[v for v in pairs if v["phenotype"]==phenotype]
        compared=next(x for x in counts if x["phenotype"]==phenotype and x["model"]==label)
        pval=next(x["published"] for x in own if x["model"]==label and x["other"].lower()=="popeve")
        summary[phenotype]=dict(VEST4_2x2={k:compared[k] for k in "abcd"},VEST4_OR=math.exp(values[label][0]),VEST4_vs_popEVE_p=pval,
                VEST4_matrix_cells=len(own),max_abs_VEST4_P_error=max(abs(v["published"]-v["stable_p"]) for v in own),largest_all_model_OR_error=max(errors))
    tsv(folder/"S4-counts.tsv",list(counts[0]),counts);tsv(folder/"S4-VEST4-pairs.tsv",list(pairs[0]),pairs)
    save(out/"STUDY-P103-SEVERITY.json",dict(status="PASS",counts=len(counts),published_VEST4_cells=len(pairs),endpoints=summary))

def evidence(x):
    if x<=.302:return "BP4_moderate"
    if x<=.449:return "BP4_supporting"
    if x>=.965:return "PP3_strong"
    if x>=.861:return "PP3_moderate"
    if x>=.764:return "PP3_supporting"
    return "indeterminate"

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--p103-workbook",type=Path,required=True)
    args=p.parse_args();p103(args.root,args.p103_workbook)
