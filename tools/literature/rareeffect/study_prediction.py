"""Verify published P141 prediction summaries without individual outcomes, scores or genotypes."""
import argparse
from collections import Counter,defaultdict
import csv
import json
import math
from pathlib import Path
import re
import statistics
from study_figures import workbook

PCTS=["10%","5%","1%","0.5%"]
LIMITS=[.05,.10,.20]


def f(row,col):
    return float(row[col])


def comparisons(wb,root):
    names=defaultdict(list)
    for _,r in wb["STable 1"]:
        if r.get("C") not in ("Quantitative","Binary"):continue
        code=f"{float(r['A']):.6f}".rstrip("0").rstrip(".")
        names[r["C"]].append((code,r["B"]))
    with (root/"audit/reference-traits.tsv").open() as s:
        source={(r["phenotype_type"],r["pheno"]) for r in csv.DictReader(s,delimiter="\t")}
    assert source=={("continuous" if t=="Quantitative" else "binary",c) for t,rs in names.items() for c,n in rs}
    tables={}
    ordinal=None
    for _,v in wb["STable 2"]:
        label=v.get("A","")
        if label.startswith("(A)") or label.startswith("(C)"):
            kind="Quantitative" if label.startswith("(A)") else "Binary"
        m=re.match(r"^\(([0-9]+)\) (.+)",label)
        if m:
            ordinal=int(m.group(1));code,n=names[kind][ordinal-1]
            key=(kind,code)
            tables[key]={}
            continue
        if ordinal and (label=="All" or label.startswith("Top/Bottom")):
            assert label not in tables[key]
            tables[key][label]=v
    assert len(tables)==100
    improvements={}
    for kind in names:
        panels=[rs for (k,c),rs in tables.items() if k==kind]
        indexes=[x["All"] for x in panels]
        improvements[kind]=dict(phenotypes=len(indexes),all_samples_RareEffect_higher_than_burden1=sum(f(k,"C")>f(k,"D") for k in indexes),
           all_samples_RareEffect_tied_burden1=sum(f(k,"C")==f(k,"D") for k in indexes),
           all_samples_RareEffect_tied_burden2=sum(f(k,"C")==f(k,"E") for k in indexes),
           all_samples_RareEffect_higher_than_burden2=sum(f(k,"C")>f(k,"E") for k in indexes),
           all_samples_RareEffect_higher_than_both_burdens=sum(f(k,"C")>max(f(k,"D"),f(k,"E")) for k in indexes),
           all_samples_SBayesRC_composite_above_common=sum(f(k,"F")>f(k,"B") for k in indexes),
           all_samples_PRSCS_composite_above_common=sum(f(k,"T")>f(k,"P") for k in indexes),
           all_samples_median_SBayesRC_composite_minus_common=statistics.median(f(k,"F")-f(k,"B") for k in indexes),
           all_samples_min_n=min(int(k["L"]) for k in indexes),all_samples_max_n=max(int(k["L"]) for k in indexes))
    lipids={}
    for id_ in ["30760","30780","30870"]:
        rows=tables["Quantitative",id_]
        fields=[("common","SBayesRC score","B"),("rare","RareEffect-PRS","C"),("composite","Composite score","F")]
        lipids[id_]={k:dict(all=f(rows["All"],col),tail_0_5=f(rows["Top/Bottom 0.5% "+grp],col)) for k,grp,col in fields}
    # S2 reports each score in the individuals whose own score is extreme; S3 holds the population grouping in one row.
    tests={}
    for kind,panel in [("Quantitative","A"),("Binary","D")]:
        for pct in PCTS:
            for lim in LIMITS:
                scores=[]
                for (k,c),rows in tables.items():
                    if k!=kind:continue
                    common=f(rows["Top/Bottom "+pct+" SBayesRC score"],"B")
                    same=f(rows["Top/Bottom "+pct+" SBayesRC score"],"F")
                    composite=f(rows["Top/Bottom "+pct+" Composite score"],"F")
                    scores.append((common,composite,same))
                tests[panel,pct,lim]=sum(x>c*(1+lim) for c,x,_ in scores)
    s3=[]
    for _,v in wb["STable 3"]:
        if not v.get("B","").startswith("Top/Bottom "):continue
        group=v["B"].split()[-1]
        binary="I" not in v
        s3.append((group,binary,v))
    for pct in PCTS:
        for lim in LIMITS:
            for panel,binary,base,combined in [("B",False,"C","H"),("C",True,"D","F"),("E",True,"D","H")]:
                rs=[v for g,b,v in s3 if g==pct and b==binary]
                assert len(rs)==(39 if binary else 61)
                tests[panel,pct,lim]=sum(f(k,combined)>f(k,base)*(1+lim) for k in rs)
    match=[]
    for _,v in wb["STable 4"]:
        lab=v.get("A","")
        if re.match(r"^\([A-F]\)",lab):panel=lab[1]
        if not lab.startswith("Improved more than ") or panel=="F":continue
        lim=int(re.search(r"(\d+)%",lab).group(1))/100
        for pct,col in zip(PCTS,"BCDE"):
            match.append(dict(panel=panel,threshold_percent=round(100*lim),tail=pct,reported=int(v[col]),calculated=tests[panel,pct,lim]))
    st19=defaultdict(list)
    for _,v in wb["STable 19"]:
        if v.get("A") not in ["All","Top/Bottom 0.5%"]:continue
        for label,pcol,common,composite in [("SBayesRC","D","B","C"),("PRS-CS","I","G","H")]:
            if v.get(pcol) in [None,"NA","NaN","-"]:continue
            try:pval=f(v,pcol)
            except ValueError:continue
            if math.isfinite(pval):st19[label+"/"+v["A"]].append((pval,f(v,composite)-f(v,common)))
    delong={k:dict(available=len(vals),p_below_0_05=sum(p<.05 for p,d in vals),improvement_p_below_0_05=sum(p<.05 and d>0 for p,d in vals),
                  holm_first_threshold_pass=min(p for p,d in vals)<.05/len(vals)) for k,vals in st19.items()}
    performance5={}
    for _,v in wb["STable 5"]:
        lab=v.get("A","")
        if re.match(r"^\([0-9]+\) ",lab):
            phenotype=re.sub(r"^\([0-9]+\) ","",lab)
            performance5[phenotype]={}
        if lab=="All" or lab in ("T/B 0.5% SBayesRC score","T/B 0.5% Composite score"):
            performance5[phenotype][lab]=[f(v,k) for k in ["B","C","D","H","I","J","N","O","P","T","U","V"]]
    ldl=performance5["LDL Cholesterol"]
    ldl_baseline=ldl["T/B 0.5% SBayesRC score"][0]
    ldl_gain={method:ldl["T/B 0.5% Composite score"][i]-ldl_baseline for i,method in zip([2,5,8,11],["RareEffect","DeepRVAT","AlphaMissense","PrimateAI-3D"])}
    assert abs(ldl_gain["RareEffect"]-.1066)<1e-8 and abs(ldl_gain["PrimateAI-3D"]-.0273)<1e-8
    sex={}
    for _,v in wb["STable 15"]:
        lab=v.get("A","")
        if re.match(r"^\([A-C]\)",lab):
            focus=lab;sex[focus]=[]
        elif v.get("B") and v.get("C") and re.fullmatch(r"[\-0-9Ee.+]+",v["B"]):
            sex[focus].append((f(v,"B"),f(v,"C")))
    sex_agree={k:dict(genes=len(v),same_sign=sum(a*b>0 for a,b in v),pearson=statistics.correlation(*zip(*v))) for k,v in sex.items()}
    direction=[]
    for _,r in wb["STable 22"]:
        if r.get("A","").startswith("(") and len(r)==1:panel=r["A"]
        if r.get("B","").isdigit() and r.get("C","").isdigit():
            n=int(r["B"]);total=int(r["C"])
            direction.append(dict(panel=panel,threshold_or_scenario=r["A"],matched=n,n=total,reported=f(r,"D"),computed=n/total))
    assert all(abs(x["computed"]-x["reported"])<1e-9 for x in direction)
    return dict(status="PASS",source="Supplementary Tables 1–5, 15, 19 and 22. Calculations use released rounded cells; no individual prediction was undertaken.",
        phenotypes_joined=len(source),whole_test_sample=improvements,tail_lipids=lipids,
        s4_checks=match,s4_exact=sum(v["reported"]==v["calculated"] for v in match),
        s4_scope="A/D compare separate common and composite score extreme groups from S2. B/C/E compare S3 risk-group columns as labeled. S4F joint-score AUC would require a joint-score-defined tail absent from the released S2 groups.",
        delong=delong,five_trait_alternative_methods=performance5,alternative_columns=["common","rare","composite"]*4,
        s5_ldl_extreme_own_score_subgroup_gains=ldl_gain,alternative_methods=["RareEffect","DeepRVAT","AlphaMissense","PrimateAI-3D"],sex_stratified_top_genes=sex_agree,reported_direction_ratios=direction)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    result=comparisons(workbook(next(a.root.glob("*MOESM4*.xlsx"))),a.root)
    (a.root/"STUDY-PREDICTION.json").write_text(json.dumps(result,indent=2)+"\n")
