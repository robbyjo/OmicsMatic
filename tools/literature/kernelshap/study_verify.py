"""Compare all three study panels, including every coefficient, prediction, SHAP value and signed importance row."""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean

def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def keyed(items,keys):
    ans={tuple(row[k] for k in keys):row for row in items}
    if len(ans)!=len(items):raise ValueError("Duplicate result keys")
    return ans

def number(x):
    return None if x in ("NA","NaN","") else float(x)

def checkerr(left,right):
    if set(left)!=set(right):raise ValueError("Missing or extra values")
    maximum=0.
    for k,x in left.items():
        y=right[k]
        if x is None or y is None:
            if x!=y:raise ValueError("Missing/finite disagreement")
        else:
            if not math.isfinite(x) or not math.isfinite(y):raise ValueError("Nonfinite value")
            maximum=max(maximum,abs(x-y))
    if maximum>1e-8:raise ValueError(f"Numeric error {maximum} exceeds 1e-8")
    return maximum

def oracle(panel,link):
    b=rows(panel/"model.tsv");fs=[r["feature"] for r in b[1:]];outcomes=list(b[0])[1:]
    fore=rows(panel/"data.tsv");prev=rows(panel/"background.tsv")
    fg=[[float(row[f]) for f in fs] for row in fore];bg=[[float(row[f]) for f in fs] for row in prev]
    effects={};pred={};baseline={}
    for o in outcomes:
        intercept=float(b[0][o]);beta=[float(r[o]) for r in b[1:]];n=len(fs)
        lin=lambda x:intercept+sum(v*w for v,w in zip(x,beta))
        pr=lambda z:1/(1+math.exp(-z)) if link=="logit" else z
        b_lin=[lin(x) for x in bg]
        mean_cols=[fmean(x[j] for x in bg) for j in range(n)]
        for row,x in zip(fore,fg):
            s=row["sample"];pred[s,o]=pr(lin(x));baseline[s,o]=fmean(pr(z) for z in b_lin)
            if link=="identity":phi=[v*(xx-mean) for xx,v,mean in zip(x,beta,mean_cols)]
            else:
                # Exact background-averaged game over every subset. Gray code switches one feature at a time.
                assert n<=10
                coal=[0.]*(1<<n);coal[0]=baseline[s,o]
                z=b_lin.copy();last=0
                for k in range(1,1<<n):
                    g=k^(k>>1);bit=g^last;j=bit.bit_length()-1;sgn=1 if g&bit else -1
                    for i,br in enumerate(bg):z[i]+=sgn*beta[j]*(x[j]-br[j])
                    coal[g]=fmean(pr(v) for v in z);last=g
                phi=[sum((coal[k|(1<<j)]-coal[k])/(n*math.comb(n-1,k.bit_count())) for k in range(1<<n) if not k&(1<<j)) for j in range(n)]
            for f,v in zip(fs,phi):effects[s,o,f]=v
    return effects,pred,baseline

def numeric_map(records,keys,value):
    return {k:number(row[value]) for k,row in keyed(records,keys).items()}

def compare_case(panel,direct,pack,link):
    effects,pred,base=oracle(panel,link)
    fields=["sample","output","feature"];pk=fields[:2]
    dsh=rows(direct/"shap.tsv");dp=rows(direct/"predictions.tsv")
    reference=numeric_map(dsh,fields,"shap");se=numeric_map(dsh,fields,"se")
    expected_importance=keyed(rows(direct/"importance.tsv"),["stratum","output","kind","term"])
    result=dict(direct=json.loads((direct/"direct.json").read_bytes()),
      shap_values=len(reference),predictions=len(pred),independent_oracle_max_absolute_shap_difference=checkerr(effects,reference),
      independent_oracle_max_prediction_error=checkerr(pred,numeric_map(dp,pk,"prediction")),
      independent_oracle_max_baseline_error=checkerr(base,numeric_map(dp,pk,"baseline")),routes={})
    for route in (["native","original","rds"] if panel.name=="nhanes" else ["native","original"]):
        folder=pack/route
        st=rows(folder/"shap.tsv");pr=rows(folder/"predictions.tsv")
        if route=="rds":
            labels={row["output"] for row in st+pr}
            if labels!={"lambda.min"}:raise ValueError(labels)
            for row in st+pr:row["output"]="asthma"
        sv=numeric_map(st,fields,"shap")
        stats=dict(shap_max_abs=checkerr(reference,sv),se_max_abs=checkerr(se,numeric_map(st,fields,"se")),
          prediction_max_abs=checkerr(pred,numeric_map(pr,pk,"prediction")),baseline_max_abs=checkerr(base,numeric_map(pr,pk,"baseline")))
        local=defaultdict(float)
        for (s,o,_),v in sv.items():local[s,o]+=v
        stats["max_local_accuracy_residual"]=checkerr(pred,{k:base[k]+v for k,v in local.items()})
        if route!="rds":
            found={};counts={};rank_cases=0
            for kind,token in (("feature","features"),("group","groups")):
                for split in ("all","strata"):
                    table=rows(pack/(route+"-"+token+"-"+split)/"importance.tsv")
                    groups=defaultdict(list)
                    for r in table:
                        k=(r["stratum"],r["output"],kind,r["feature_group"])
                        if k in found: raise ValueError("Repeated group")
                        found[k]=number(r["mean_abs_shap"]);counts[k]=int(r["samples"])
                        groups[k[:2]].append((int(r["rank"]),found[k]))
                    for rs in groups.values():
                        rs.sort();values=[v for _,v in rs]
                        if any(a+1e-12<b for a,b in zip(values,values[1:])):raise ValueError("Rank order")
                        rank_cases+=1
            stats["aggregate_rows"]=len(found);stats["rank_lists"]=rank_cases
            stats["importance_max_abs"]=checkerr({k:number(r["mean_abs"]) for k,r in expected_importance.items()},found)
            if counts!={k:int(v["n"]) for k,v in expected_importance.items()}:raise ValueError("Sample count")
        result["routes"][route]=stats
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","panels","direct","package","out"):p.add_argument("--"+name,type=Path,required=True)
    args=p.parse_args();cases={}
    for panel,link in (("nhanes","identity"),("nhanes","logit"),("published","identity")):
        key=panel+"-"+link;cases[key]=compare_case(args.panels/panel,args.direct/key,args.package/key,link)
    with args.jar.open("rb") as f:jarsha=hashlib.file_digest(f,"sha256").hexdigest()
    ans=dict(status="PASS",jar_sha256=jarsha,cases=cases,tolerance=1e-8,
             scope="The original All of Us participant inputs are controlled. The six published weight sets and independent NHANES software comparison are qualified.")
    with args.out.open("x") as f:json.dump(ans,f,indent=2);f.write("\n")

if __name__=="__main__":main()
