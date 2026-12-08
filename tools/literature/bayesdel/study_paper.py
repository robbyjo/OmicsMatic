"""Independently replay P103 aggregate comparisons and P174 original score/figure evidence."""
import argparse,collections,csv,itertools,json,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from study_extract import sheet,tsv

def dump(path,data):path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
def coarse(x):
    if x>=.13:return "red"
    if x<=-.18:return "green"
    return "yellow"
def p174(root):
    import pymupdf
    folder=root/"P174";rows=pd.read_csv(folder/"S5-bayesdel.tsv",sep="\t");pg=pymupdf.open(folder/"mmc1.pdf")[26]
    words=pg.get_text("words");colors={(1.,0.,0.):"red",(1.,1.,0.):"yellow",(.573,.816,.314):"green"}
    cells=sorted([(d["rect"].y0,d["rect"].y1,colors[tuple(round(k,3) for k in d["fill"])]) for d in pg.get_drawings() if d["fill"] and tuple(round(k,3) for k in d["fill"]) in colors and abs(d["rect"].x0-496)<1 and 50<d["rect"].width<59],key=lambda v:v[0])
    assert len(cells)==11
    data=[];scores=[]
    for (_,r),(lo,hi,color) in zip(rows.iterrows(),cells):
        printed=[w[4] for w in words if 496<w[0]<551 and lo<(w[1]+w[3])/2<hi]
        assert len(printed)==1
        add=r.BayesDel_addAF_score;no=r.BayesDel_noAF_score
        assert abs(float(printed[0])-add)<.001
        data.append(dict(addAF=add,noAF=no,printed=float(printed[0]),paper_color=color,addAF_color=coarse(add),noAF_color=coarse(no),abs_printed_vs_addAF=abs(float(printed[0])-add),abs_printed_vs_noAF=abs(float(printed[0])-no)))
        scores.extend([dict(row=len(data),flavor="addAF",score=add),dict(row=len(data),flavor="noAF",score=no)])
    tsv(folder/"S2-evidence-input.tsv",["row","flavor","score"],scores)
    cnt=lambda k:dict(collections.Counter(x[k] for x in data))
    result=dict(status="PASS",source="P174 S2 p.27 and S5",variants=len(data),MANE="NM_012308.3",
      colors_printed=cnt("paper_color"),using_addAF_colors=cnt("addAF_color"),using_noAF_colors=cnt("noAF_color"),
      printed_colors_agree_addAF=sum(x["paper_color"]==x["addAF_color"] for x in data),printed_colors_agree_noAF=sum(x["paper_color"]==x["noAF_color"] for x in data),
      printed_scores_within_001_addAF=sum(x["abs_printed_vs_addAF"]<.001 for x in data),printed_scores_within_001_noAF=sum(x["abs_printed_vs_noAF"]<.001 for x in data),
      max_abs_display_error_addAF=max(x["abs_printed_vs_addAF"] for x in data),
      matching_addAF_scores_truncated_to_3_decimals=sum(x["printed"]==math.trunc(x["addAF"]*1000)/1000 for x in data),
      matching_addAF_scores_rounded_to_3_decimals=sum(x["printed"]==round(x["addAF"],3) for x in data),
      dbNSFP_research_call_counts={k:rows[k].value_counts().to_dict() for k in ["BayesDel_addAF_pred","BayesDel_noAF_pred"]},
      warning="P174 printed addAF values and used cutoffs from Pejaver et al., whose calibration is for noAF. Red/yellow/green show the paper's supporting-evidence interpretation, separate from original D/T research calls.")
    dump(root/"STUDY-P174.json",result)

def p103_odds(root):
    p=root/"P103";tab=pd.read_csv(p/"S4-published.tsv",sep="\t",keep_default_na=False);out=[];pair=[];summary={}
    for endpoint in ["death","onset"]:
        raw=tab[tab.B==endpoint]
        tag=endpoint.title()+" P-Values";row=tab.index[tab.A==tag][0]+1
        keys={v:k for k,v in tab.iloc[row].items() if k!="A" and v}
        ptab=tab.iloc[row+1:row+1+len(keys)].set_index("A");assert set(keys)==set(ptab.index)
        models={};errs=[]
        for _,r in raw.iterrows():
            a,b,c,d=tuple(int(r[i]) for i in "CDEF");value=a*d/(b*c)
            se=math.sqrt(sum(1/v for v in [a,b,c,d]));errs.append(abs(value-float(r.G)))
            out.append(dict(model=r.A,phenotype=endpoint,a=a,b=b,c=c,d=d));models[r.A]=(math.log(value),se)
        largest=0.;underflow=0;largest_clipped=0.
        for m,n in itertools.product(keys,repeat=2):
            l,se=models[m];q,te=models[n];z=(l-q)/math.hypot(se,te)
            symmetric=math.erfc(abs(z)/math.sqrt(2));reported=float(ptab.at[m,keys[n]])
            literal=2*(1-stats.norm.cdf(abs(z)))
            largest=max(largest,abs(symmetric-reported));largest_clipped=max(largest_clipped,abs(literal-reported))
            underflow+=int(reported==0 and symmetric>0)
            pair.append(dict(phenotype=endpoint,model=m,other=n,reported=reported,z=z,stable_p=symmetric,literal_p=literal))
        summary[endpoint]=dict(model_count_rows=len(raw),reported_comparison_models=len(keys),published_P_values_checked=len(keys)**2,max_abs_OR_error=max(errs),
                max_abs_P_error_stable=largest,max_abs_P_error_literal=largest_clipped,printed_zeros_with_positive_stable_P=underflow,
                odds_ratios={m:math.exp(models[m][0]) for m in ["BayesDel_addAF","BayesDel_noAF"]},pair_addAF_vs_noAF_p=float(ptab.at["BayesDel_addAF",keys["BayesDel_noAF"]]))
        assert max(errs)<1e-8 and largest<1e-12
    tsv(p/"S4-odds-input.tsv",["model","phenotype","a","b","c","d"],out)
    tsv(p/"S4-comparisons.tsv",list(pair[0]),pair)
    dump(root/"STUDY-P103-ODDS.json",dict(status="PASS",summary=summary,original="The supplementary file gives counts, ORs and P values. Nonzero tiny probabilities sometimes print as zero. MVP has count rows but no P comparison row."))

def assess(frame):
    s=frame.dropna(subset=["BayesDel_noAF"]).groupby(["cohort","subject_id"],as_index=False).BayesDel_noAF.max().sort_values("BayesDel_noAF",ascending=False)
    y=(s.cohort=="SDD").astype(int).to_numpy();x=s.BayesDel_noAF.to_numpy();positive=int(y.sum());negative=int(len(s)-positive)
    assert positive>=2982 and negative>0
    ix=np.r_[np.where(np.diff(x)!=0)[0],len(s)-1];tp=np.cumsum(y)[ix];last=np.r_[0,tp[:-1]];precision=tp/(ix+1)
    rank=stats.rankdata(x)
    return dict(rows=int(len(frame)),finite_observations=int(frame.BayesDel_noAF.notna().sum()),subjects=len(s),
            positive_subjects=positive,negative_subjects=negative,tie_blocks=len(ix),AP=float(np.sum((tp-last)*precision)/positive),
            AUROC=float((np.sum(rank[y==1])-positive*(positive+1)/2)/(positive*negative)),
            AP_at_2982=float(np.sum((np.minimum(2982,tp)-np.minimum(2982,last))*precision)/2982))
def p103_rank(root):
    p=root/"P103";s=pd.read_csv(p/"S5-private.tsv",sep="\t")
    genes=sheet(next(p.glob("*.xlsx")),3);next(genes);hdr=next(genes)
    g=pd.DataFrame(genes).rename(columns=hdr)
    G=set(g.loc[g.ddg2p=="1","gene"]);K=set(g.loc[g.dev_disorder_known=="1","gene"])
    cases=s.cohort=="SDD";control=s.cohort=="control";assert (cases|control).all()
    assert np.array_equal(s.loc[cases,"ap_test_set"].astype(bool),s.loc[cases,"gene"].isin(K))
    pop=s[s.gene.isin(G)&cases].subject_id.unique()
    known=s[s.ap_test_set.eq(1)&cases].subject_id.unique()
    sets={"all_cases":s,"flagged_variants":s[s.ap_test_set.eq(1)],"all_observations_from_flagged_cases":s[control|s.subject_id.isin(known)],
        "ddg2p_variants":s[control|s.gene.isin(G)],"all_observations_from_ddg2p_cases":s[control|s.subject_id.isin(pop)]}
    s1=pd.read_csv(p/"S1-published.tsv",sep="\t");m=s1[s1.A=="BayesDel_noAF"].iloc[0]
    results={};ordinal={v:str(i+1) for i,v in enumerate(sorted(s.subject_id.unique()))}
    for kind,t in sets.items():
        result=assess(t);result["published_comparator"]=float(m.C if kind=="all_cases" else m.B)
        result["difference_from_published"]=result["AP_at_2982"]-result["published_comparator"];results[kind]=result
        df=pd.DataFrame(dict(unit=t.subject_id.map(ordinal),label=t.cohort.eq("SDD").astype(int),score=t.BayesDel_noAF))
        df.to_csv(p/("benchmark-"+kind+".tsv"),sep="\t",index=False,na_rep="NA")
    assert abs(results["all_cases"]["difference_from_published"])<5e-10
    result=dict(status="PASS",source_rows=len(s),distinct_allele_keys=s[["chrom","pos","ref","alt"]].drop_duplicates().shape[0],
       tested_source_scope="S5 published de novo variant measurements aggregated to each subject's maximum finite noAF score. AP uses weighted precision changes at complete equal-score blocks. Expected positives=2,982.",
       released_ddg2p_genes=len(G),released_dev_disorder_genes=len(K),cases_with_S5_flag=len(known),cases_with_S2_ddg2p_variant=len(pop),
       missing_variant_scores=int(s.BayesDel_noAF.isna().sum()),results=results,
       published_S1_metrics={k:float(m[c]) for k,c in [("DMS_mean_spearman","D"),("ClinVar_2019_mean_gene_AUC","E"),("ClinVar_2020_mean_gene_AUC","F"),("de_novo_UKBB_50pct","G"),("de_novo_UKBB_100pct","H"),("WES_UKBB_50pct","I"),("WES_UKBB_100pct","J")]},
       limitation="The release supplies counts for death/onset but lacks the variant-level Orphanet severity join and benign cutoff values. The source benchmark code is absent from v1.0.0. The article reports 5,625 cases in its 53% excess calculation. S5's row eligibility flag includes cases in the broader dev_disorder_known union, not exactly the DDG2P gene list.")
    dump(root/"STUDY-P103-RANK.json",result)
if __name__=="__main__":
    ar=argparse.ArgumentParser();ar.add_argument("root",type=Path);ar.add_argument("--pymupdf",type=Path,required=True)
    a=ar.parse_args();sys.path.insert(0,str(a.pymupdf.resolve()));p174(a.root);p103_odds(a.root);p103_rank(a.root)
