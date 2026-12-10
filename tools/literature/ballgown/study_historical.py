"""Compare both R releases with every stored Griffith 2024 Ballgown test and measure row membership."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

def table(path):
    with path.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    by={r["id"]:r for r in rows}
    if len(by)!=len(rows): raise ValueError("Duplicate source IDs: "+str(path))
    return by

def number(text):
    return math.nan if text in ("","NA","NaN") else float(text)

def compare(a,b):
    overlap=a.keys() & b.keys()
    fields={}
    for key in ("fc","pval","qval"):
        exact=close=invalid=nonfinite=0; delta=scaled=0.
        for oid in overlap:
            u=number(a[oid][key]);v=number(b[oid][key])
            if not (math.isfinite(u) and math.isfinite(v)):
                if math.isfinite(u)!=math.isfinite(v):invalid+=1
                else:nonfinite+=1
                continue
            d=abs(u-v);s=d/max(1,abs(u),abs(v))
            exact+=u==v;close+=s<=1e-10;delta=max(delta,d);scaled=max(scaled,s)
        fields[key]=dict(finite_pairs=len(overlap)-invalid-nonfinite,shared_nonfinite=nonfinite,
                         missing_disagreements=invalid,identical=exact,within_scaled_1e10=close,
                         max_abs_difference=delta,max_scaled_difference=scaled)
    return dict(reference_rows=len(a),observed_rows=len(b),reference_only=len(a.keys()-b.keys()),
                observed_only=len(b.keys()-a.keys()),shared_rows=len(overlap),statistics=fields,
                nominal_decision_mismatches=sum((number(a[k]["pval"])<.05)!=(number(b[k]["pval"])<.05) for k in overlap),
                fdr_decision_mismatches=sum((number(a[k]["qval"])<.05)!=(number(b[k]["qval"])<.05) for k in overlap))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("reported","direct236","direct246","out"):
        p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    cases={};editions={"2.36.0":a.direct236,"2.46.0":a.direct246}
    for feature in ("gene","transcript"):
        for kind in ("","_filtered","_sig"):
            fn=f"UHR_vs_HBR_{feature}_results{kind}.tsv"
            historic=table(a.reported/fn)
            case={v:compare(historic,table(src/fn)) for v,src in editions.items()}
            case["r_release_pair"]=compare(table(a.direct236/fn),table(a.direct246/fn))
            cases[fn]=case
    result=dict(status="MEASURED",source="Griffith Lab 2024 public pooled human reference RNA course results",
                samples=6,design="three UHR and three HBR; original type covariate, default factor order HBR,UHR",
                filter="Rebuild object after transcript sample variance >1 before the second stattest, then keep nominal P<0.05.",
                scope="Two independent upstream R releases, matched by feature identifier. All missing cells retained in audit.",
                cases=cases)
    with a.out.open("x") as out: json.dump(result,out,indent=2);out.write("\n")
if __name__=="__main__":main()
