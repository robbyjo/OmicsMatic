"""Compare all 17 released fields without exporting named or ranked interactions."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path


NUMERIC = {"SpecSum","AvgSpec","NumReplicates","AvgP","MaxP","TopoAvgP","TopoMaxP","SaintScore","logOddsScore","FoldChange","BFDR"}


def table(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream,delimiter="\t"))
    keyed = {(r["Bait"],r["Prey"]):r for r in rows}
    if len(keyed)!=len(rows):
        raise ValueError("Duplicate published key")
    return keyed


def compare(ref, got):
    if ref.keys()!=got.keys():
        raise ValueError("Different bait/anonymous-prey row universe")
    fields={}
    for col in next(iter(ref.values())):
        if col not in NUMERIC:
            fields[col] = {"disagreements":sum(ref[k][col]!=v[col] for k,v in got.items())}
            continue
        delta=[]
        nonfinite=0
        for k,v in got.items():
            a,b=float(v[col]),float(ref[k][col])
            if not math.isfinite(a) or not math.isfinite(b):
                nonfinite+=a!=b
            else:
                delta.append(abs(a-b))
        fields[col]=dict(disagreements=nonfinite+sum(d>1e-9 for d in delta),nonfinite_disagreements=nonfinite,
                         max_finite_difference=max(delta,default=0))
    rp={k for k,v in ref.items() if float(v["BFDR"])<=0.05}
    cp={k for k,v in got.items() if float(v["BFDR"])<=0.05}
    return {"rows":len(ref),"fields":fields,"threshold":{"source":len(rp),"recalculated":len(cp),"shared":len(rp&cp),
            "source_only":len(rp-cp),"recalculated_only":len(cp-rp),"disagreements":len(cp^rp)}}


def rounding_bound(rows):
    # The 3.6.1 writer prints two decimals. A larger printed AvgP is surely above
    # the focal score; any number of rows in its same class may be above it.
    # The lower BFDR extremum takes only surely higher scores, at their upper ends.
    # The upper extremum also includes all other tied printed scores, at lower ends.
    cells = Counter(round(100*float(r["AvgP"])) for r in rows.values())
    bounds={}
    for p, n in cells.items():
        higher=[(v,k) for v,k in cells.items() if v>p]
        h=sum(k for v,k in higher)
        lo=1-sum(min(1,(v+.5)/100)*k for v,k in higher)/h if h else 0
        eligible=h+n-1
        hi=1-(sum(max(0,(v-.5)/100)*k for v,k in higher)+max(0,(p-.5)/100)*(n-1))/eligible if eligible else 0
        bounds[p]=(lo,hi)
    gaps=[]
    for r in rows.values():
        lo,hi=bounds[round(100*float(r["AvgP"]))]
        b=float(r["BFDR"])
        gaps.append(max(0.0,lo-b-.005,b-hi-.005))
    return dict(rows=len(rows),outside=sum(g>1e-9 for g in gaps),max_violation_after_rounding=max(gaps),
                rule="Original list_output() uses mean of 1-AvgP for strictly larger unrounded AvgP. Empty upper set gives 0. This bound allows every tie ordering and two-decimal rounding in both columns.")


def audit(stage):
    source=table(stage/"panel/published.tsv")
    results={}
    summaries={}
    for group in ["T1","T2","pooled"]:
        ref={k:v for k,v in source.items() if k[0]==group or group=="pooled"}
        for scenario in ["keep","omit","top3"]:
            name=group+"-"+scenario
            f=stage/"direct"/name/"list.txt"
            out=table(f)
            summary=compare(ref,out)
            summary["output_sha256"]=hashlib.sha256(f.read_bytes()).hexdigest()
            results[name]=summary
        if group!="pooled":
            rb=rounding_bound(ref)
            direct=table(stage/"direct"/(group+"-omit")/"list.txt")
            check=rounding_bound(direct)
            assert check["outside"]==0
            delta=Counter(f"{float(ref[k]['logOddsScore'])-float(r['logOddsScore']):.2f}" for k,r in direct.items()
                          if math.isfinite(float(ref[k]['logOddsScore'])) and math.isfinite(float(r['logOddsScore'])))
            summaries[group]=dict(published=rb,software_positive_control=check,finite_published_minus_rerun_logodds=dict(delta),
                 published_nonfinite_logodds=sum(not math.isfinite(float(r["logOddsScore"])) for r in ref.values()))
        kept=table(stage/"direct"/(group+"-keep")/"list.txt")
        omitted=table(stage/"direct"/(group+"-omit")/"list.txt")
        assert kept==omitted
        results[group+"-keep"]["zero_policy_same_values_by_key"]=True
        results[group+"-keep"]["zero_policy_same_row_order"]=(list(kept)==list(omitted))
    assert sum(s["published"]["outside"] for s in summaries.values())==611
    for group in ["T1","T2"]:
        assert results[group+"-top3"]["output_sha256"]==results[group+"-omit"]["output_sha256"]
        for field in ["Spec","SpecSum","AvgSpec","NumReplicates","ctrlCounts","FoldChange"]:
            assert results[group+"-omit"]["fields"][field]["disagreements"]==0
    assert [results[g+'-omit']['threshold']['disagreements'] for g in ['T1','T2','pooled']]==[16,4,94]
    def selected_proteins(rows):
        by={b:{p for (group,p),r in rows.items() if group==b and float(r["BFDR"])<=.05} for b in ("T1","T2")}
        return by, by["T1"]|by["T2"]
    def union_summary(by,ids):
        return {"unique":len(ids),"both_conditions":len(by["T1"] & by["T2"]),
                "T1_only":len(by["T1"]-by["T2"]),"T2_only":len(by["T2"]-by["T1"])}
    published,recorded=selected_proteins(source)
    matched,rerun=selected_proteins(table(stage/"direct/T1-omit/list.txt")|table(stage/"direct/T2-omit/list.txt"))
    figure=dict(rule="Figure 5a says enrichment over IgG in at least one condition at BFDR <= 0.05 with three donors.",
                published=union_summary(published,recorded),direct_matched=union_summary(matched,rerun),
                shared_unique=len(recorded&rerun),published_only=len(recorded-rerun),direct_only=len(rerun-recorded),
                scope="These are unique anonymous table protein IDs. The diagram's node set and layout were not provided as machine-readable edge data.")
    return dict(status="MEASURED",version="3.6.1",figure5a_union=figure,inputs="Anonymous reconstructions of journal Supplementary Table 4",
                public_rows=len(source),unique_prey=len({p for b,p in source}),published_replicates=3,published_controls=3,
                matched_figure_rule="BFDR <= 0.05",cases=results,rounding_bounds=summaries,
                limits="These condition-wide tests assess the displayed published row universe. The original run command, complete input universe and any prepublication filtering are unavailable.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--figure",action="store_true",help="Write the separate Figure 5a union comparison.")
    a=cli.parse_args()
    result=audit(a.stage)
    figure=result.pop("figure5a_union")
    if a.figure:
        result=dict(status="MEASURED",source="P032 Figure 5a and Supplementary Table 4",**figure)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
