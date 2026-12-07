"""Compare historical K562 BEDTools intersections with the published P153 eQTL counts."""
import argparse
from collections import Counter,defaultdict
import csv
import json
from pathlib import Path
import subprocess


def read(path):
    with path.open() as source:return list(csv.DictReader(source,delimiter="\t"))


def counts(variants,overlaps):
    acc=defaultdict(lambda:defaultdict(set))
    for v in variants:
        c,s,e,vid,g,tissue,pip,d=v
        for b in {int(d),30000}:
            tab=acc[tissue,b]
            tab["n1"].add((c,s,e));tab["q_total"].add((c,s,e,g))
    for v in overlaps:
        c,s,e,vid,g,tissue,pip,d=v[:8]
        for b in {int(d),30000}:
            tab=acc[tissue,b]
            if b==30000 or float(v[13])>=.177:tab["x1"].add(vid)
            if float(v[13])<.177:continue
            tab["q_overlap"].add((c,s,e,g))
            if v[12]==g:tab["q_link"].add((c,s,e,g))
    return {k:{f:len(v[f]) for f in ["x1","n1","q_overlap","q_link","q_total"]} for k,v in acc.items()}


def main(a):
    with (a.prepared/"variants.bed").open() as f:variants=list(csv.reader(f,delimiter="\t"))
    command=[a.bedtools,"intersect","-wa","-wb","-a",str(a.prepared/"variants.bed"),"-b",str(a.prepared/"predictions-fixed-and-all-peaks.bed")]
    with subprocess.Popen(command,stdout=subprocess.PIPE,text=True) as process:
        output=counts(variants,csv.reader(process.stdout,delimiter="\t"))
        assert process.wait()==0
    get=lambda f:[r for r in read(a.records/"fine_grained_analysis"/f) if r["Biosample"]=="K562" and r["method"]=="scE2G_multiome"]
    enrich=get("allMatchedEnrichments.tsv");rec=get("allMatchedPredictionMetrics.tsv")
    paper=defaultdict(dict)
    for d,names in [(enrich,{"x1":"nVariantsOverlappingEnhancers","n1":"nVariantsGTExTissue"}),
               (rec,{"q_overlap":"nVariantGenePairsOverlappingEnhancers","q_link":"nVariantsOverlappingEnhancersCorrectGene","q_total":"total.variants"})]:
        for r in d:paper[r["GTExTissue"],int(r["distance_max"])].update({k:int(r[col]) for k,col in names.items()})
    entries=[]
    for key in sorted(paper):
        obs=output.get(key,dict.fromkeys(["x1","n1","q_overlap","q_link","q_total"],0))
        entries.append(dict(tissue=key[0],distance_max_kb=key[1],paper=paper[key],observed=obs,
                       equal_counts=sum(v==paper[key][col] for col,v in obs.items())))
    report={"rows":entries,"field_comparisons":5*len(entries),"exact_source_count_matches":sum(x["equal_counts"] for x in entries),
            "benchmark":"Public K562 Xu scE2G Multiome default 0.177 and blood/spleen fine PIP0.5; complete autosomes. Source-publication overlap definition differs from recall pair counting. Published common background count used only in the separate count-table verification."}
    a.out.write_text(json.dumps(report,indent=2)+"\n")
    print([(r["tissue"],r["distance_max_kb"],r["equal_counts"]) for r in entries])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--bedtools",default="bedtools")
    for k in ["records","prepared","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
