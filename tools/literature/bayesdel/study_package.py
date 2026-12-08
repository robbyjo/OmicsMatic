"""Qualify the installed BayesDel JAR on the two papers' original published tables."""
import argparse
import collections
import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

def read(file):
    return pd.read_csv(file, sep="\t", float_precision="round_trip")

def run(jar, op, dest, *args):
    subprocess.run(["java", "-jar", str(jar), "bayesdel", op, *map(str,args),
                    "--out", str(dest)], check=True)

def group_comparison(frame, outputs, expected):
    grouped=frame.groupby("unit").agg(label=("label","first"),score=("score","max"))
    assert frame.groupby("unit").label.nunique().max()==1
    nonmissing=grouped.dropna().sort_values("score",ascending=False)
    y=nonmissing.label.to_numpy(); x=nonmissing.score.to_numpy()
    ends=np.r_[np.where(np.diff(x)!=0)[0],len(x)-1]; tp=np.cumsum(y)[ends]
    counts=ends+1
    manual=np.column_stack([x[ends],tp,counts-tp,tp/counts,tp/tp[-1]])
    result=read(outputs/"metrics.tsv").iloc[0]
    assert (result.units,result.missing_units,result.positives,result.negatives)==(len(grouped),len(grouped)-len(nonmissing),expected["positive_subjects"],expected["negative_subjects"])
    assert result.max_positives==2982
    curve=read(outputs/"precision-recall.tsv")
    cols=["threshold","true_positives","false_positives","precision","recall"]
    assert len(curve)==len(ends)==expected["tie_blocks"]
    error=np.max(np.abs(curve[cols].to_numpy()-manual),axis=0)
    delta=max(abs(result.average_precision-expected["AP"]),abs(result.roc_auc-expected["AUROC"]),abs(result.capped_average_precision-expected["AP_at_2982"]))
    assert max(error)<1e-12 and delta<1e-12
    return dict(input_rows=len(frame),scored_subjects=len(nonmissing),missing_subjects=int(result.missing_units),
                tie_blocks=len(ends),maximum_curve_column_errors=dict(zip(cols,error.tolist())),largest_AP_or_AUC_error=delta,
                capped_average_precision=result.capped_average_precision,average_precision=result.average_precision,AUROC=result.roc_auc)

def study(root,jar,sha):
    digest=hashlib.sha256()
    with jar.open("rb") as src:
        for block in iter(lambda:src.read(1<<20),b""): digest.update(block)
    assert digest.hexdigest()==sha
    panel=root/"P103";out=root/"qualified";out.mkdir(exist_ok=True)
    ranks=json.loads((root/"STUDY-P103-RANK.json").read_text())["results"]
    ranks["reference-recovered"]=json.loads((root/"STUDY-SENSITIVITY.json").read_text())["secondary_reference_recovered"]
    metrics={}
    for name,expected in ranks.items():
        inp=panel/("benchmark-"+name+".tsv");dest=out/name
        run(jar,"benchmark",dest,"--input",inp,"--label","label","--unit","unit","--score","score","--max-positives",2982)
        metrics[name]=group_comparison(read(inp),dest,expected)
    dest=out/"severity-odds"
    run(jar,"severity-odds",dest,"--input",panel/"S4-odds-input.tsv")
    o=read(dest/"odds.tsv");p=read(dest/"pairwise.tsv");paper=read(panel/"S4-published.tsv")
    evidence=paper[paper.B.isin(["death","onset"])].set_index(["B","A"])
    err=[]
    for v in o.itertuples():
        orig=evidence.loc[(v.phenotype,v.model)]
        assert all(int(orig[src])==getattr(v,k) for src,k in zip("CDEF","abcd"))
        err.append(abs(v.odds_ratio-float(orig.G)))
    comparisons=read(panel/"S4-comparisons.tsv")
    comp=p.merge(comparisons,left_on=["phenotype","model1","model2"],right_on=["phenotype","model","other"],validate="one_to_one")
    assert (len(o),len(p),len(comp))==(40,800,722)
    e1=(comp.published_form_p-comp.reported).abs().max()
    e2=(comp.upper_tail_p-comp.stable_p).abs().max()
    assert max(max(err),e1,e2)<1e-12
    odds=dict(count_rows=len(o),published_pairwise_cells=len(comp),computed_pairwise_cells=len(p),max_OR_error_vs_published=max(err),
              max_literal_P_error_vs_published=e1,max_upper_tail_P_error_vs_independent=e2,
              published_zero_with_nonzero_stable_tail=int(((comp.reported==0)&(comp.upper_tail_p>0)).sum()))
    p174={}
    source=read(root/"P174/S5-bayesdel.tsv")
    for model,scheme in [("noAF","pejaver"),("addAF","p174-display")]:
        col="BayesDel_"+model+"_score"; dest=out/("P174-"+model)
        run(jar,"evidence",dest,"--input",root/"P174/S5-bayesdel.tsv","--score",col,"--model",model,"--scheme",scheme)
        t=read(dest/"evidence.tsv")
        def expected(x):
            if model=="addAF":return "pathogenic_direction" if x>=.13 else "benign_direction" if x<=-.18 else "indeterminate"
            if x<=-.36:return "BP4_moderate"
            if x<=-.18:return "BP4_supporting"
            if x>=.50:return "PP3_strong"
            if x>=.27:return "PP3_moderate"
            return "PP3_supporting" if x>=.13 else "indeterminate"
        assert len(t)==11 and t.category.tolist()==[expected(x) for x in source[col]] and max(abs(t.score-source[col]))<1e-14
        assert t.row.tolist()==list(range(1,12))
        p174[model]=dict(scheme=scheme,rows=len(t),categories=dict(collections.Counter(t.category)),rows_matching_independent=11)
    audit=json.loads((root/"STUDY-P174.json").read_text())
    p174["original_pdf_fills_matched"]=dict(addAF=audit["printed_colors_agree_addAF"],noAF=audit["printed_colors_agree_noAF"])
    result=dict(status="PASS",jar_sha256=sha,P103_subject_rankings=metrics,P103_severity_odds=odds,P174_evidence=p174,
                total_subject_rank_tie_blocks_checked=sum(x["tie_blocks"] for x in metrics.values()),
                scientific_limits="The complete S1 all-case comparison is reproduced. S1's diagnosed-case value remains unresolved. Source-score recovery is a sensitivity. P174 display uses addAF and the cited clinical calibration applies to noAF.")
    (root/"BENCHMARK-COMPARISON.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path);parser.add_argument("jar",type=Path);parser.add_argument("sha256")
    args=parser.parse_args();study(args.root,args.jar,args.sha256)
