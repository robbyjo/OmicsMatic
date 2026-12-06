"""Verify every paired browser arc against its reciprocal, published loop totals and true anchor intervals."""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path

import pyBigWig

TOTALS={"vRG":136389,"oRG":144089,"OPC":140297,"MG":135123}
BIN=2000


def study(sources):
    with pyBigWig.open(str(sources/"P046-anchors.bb")) as bb:
        chroms=bb.chroms()
        anchors={(c,s,e) for c,l in chroms.items() for s,e,*_ in (bb.entries(c,0,l) or [])}
    bins={(c,i*BIN) for c,s,e in anchors for i in range(s//BIN, (e+BIN-1)//BIN)}
    report={}
    for cell,count in TOTALS.items():
        found={}
        with gzip.open(sources/(cell+"_PLAC.arcplot.gz"),"rt") as f:
            for line in f:
                c,a,b,other,idx,direction=line.rstrip().split("\t")
                c2,part=other.split(":")
                region,score=part.split(",")
                u,v=region.split("-")
                i=int(idx)
                left=(c,int(a),int(b));right=(c2,int(u),int(v))
                assert i>=1 and i not in found and direction=="." and left[0]==right[0]
                assert left[2]-left[1]==right[2]-right[1]==BIN and left[1]%BIN==right[1]%BIN==0
                found[i]=(left,right,score)
        assert len(found)%2==0 and set(found)==set(range(1,len(found)+1))
        cats=Counter(); dist=0; scores=[]; unique=set()
        for i in range(1,len(found)+1,2):
            left,right,score=found[i]
            assert found[i+1]==(right,left,score)
            key=(left,right)
            assert key not in unique and left[1]<right[1]
            unique.add(key)
            n=sum((x[0],x[1]) in bins for x in key)
            cats[["NOT","XOR","AND"][n]]+=1
            dist+=right[1]-left[1]
            scores.append(float(score))
        st=len(unique)
        report[cell]=dict(browser_records=len(found),reciprocal_arc_pairs=st,paper_loops=count,
                          difference_from_paper_count=st-count,interaction_sets=dict(cats),XOR_fraction=cats["XOR"]/st,
                          mean_separation_bp=dist/st,score_formula="negative natural logarithm of FDR",
                          smallest_fdr_score=min(scores),scores_consistent_with_fdr_below_0_01=sum(x > -math.log(0.01) for x in scores),
                          finite_scores=sum(math.isfinite(x) for x in scores))
    return dict(backend="Public Arima v2.0 browser output plus authors' universal anchor BigBed",
                original_anchor_peaks=len(anchors),original_anchor_2kb_bins=len(bins),paper_anchor_peaks=24167,paper_anchor_2kb_bins=47412,
                published_arcs=report,all_four_published_counts_equal=all(v["difference_from_paper_count"]==0 for v in report.values()))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["sources","out"]:p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    with a.out.open("x") as out:
        json.dump(study(a.sources),out,indent=2)
        out.write("\n")
