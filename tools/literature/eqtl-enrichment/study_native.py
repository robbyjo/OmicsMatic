"""Verify P153 published metrics and an independent genome-wide BEDTools K562 comparison."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def value(s):
    return math.nan if s in {"NA","NaN",""} else float(s)


def metrics(prepared,actual):
    source=table(prepared);output=table(actual)
    assert [r["id"] for r in source]==[r["id"] for r in output]
    result={}
    for col in source[0]:
        if col=="id":continue
        stats={"finite":0,"missing":0,"infinite":0,"max_scaled_error":0.,"max_abs_error":0.,"max_log10_error":0.}
        for left,right in zip(source,output):
            x,y=value(left[col]),value(right[col])
            if math.isfinite(x) and math.isfinite(y):
                stats["finite"]+=1
                dif=abs(x-y);stats["max_abs_error"]=max(stats["max_abs_error"],dif)
                stats["max_scaled_error"]=max(stats["max_scaled_error"],dif/max(1,abs(x),abs(y)))
                if (x==0)!=(y==0):raise ValueError("Different zero class")
                if x>0 and y>0:stats["max_log10_error"]=max(stats["max_log10_error"],abs(math.log10(x)-math.log10(y)))
            elif math.isnan(x) and math.isnan(y):stats["missing"]+=1
            elif x==y:stats["infinite"]+=1
            else:raise ValueError("Nonfinite classes differ")
        assert stats["max_scaled_error"]<1e-11 and stats["max_log10_error"]<1e-9
        result[col]=stats
    return {"rows":len(source),"statistics":result,"values_compared":len(source)*len(result)}


def main(a):
    report={"jar_sha256":hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest(),
            "metrics":metrics(a.expected,a.metrics/"metrics.tsv")}
    obs=json.loads(a.bedtools_evidence.read_bytes())["rows"]
    bykey={(r["tissue"],r["distance_max_kb"]):r["paper"] for r in obs}
    nc=0
    for name,columns in [("distance-enrichment.tsv",{"x1":"nVariantsOverlappingEnhancers","n1":"nVariantsGTExTissue"}),
                         ("distance-recall.tsv",{"q_overlap":"nVariantGenePairsOverlappingEnhancers","q_link":"nVariantsOverlappingEnhancersCorrectGene","q_total":"total.variants"})]:
        for row in table(a.benchmark/name):
            key=(row["GTExTissue"],int(row["distance_max"]))
            for f,col in columns.items():
                if bykey[key][f]!=int(row[col]):raise ValueError("Paper K562 count mismatch")
                nc+=1
    assert nc==50
    # Original R parses a headerless common intersection as header=TRUE.
    command=[a.bedtools,"intersect","-wa","-wb","-a",str(a.background),"-b",str(a.prepared/"predictions-fixed-and-all-peaks.bed")]
    seen=set();thresholded=set();count=0
    with subprocess.Popen(command,stdout=subprocess.PIPE,text=True) as proc:
        rows=csv.reader(proc.stdout,delimiter="\t");first=next(rows)
        for row in rows:
            count+=1;seen.add(row[3])
            if float(row[-1])>=.177:thresholded.add(row[3])
        if proc.wait():raise RuntimeError("BEDTools failed")
    with a.background.open() as f:denominator=sum(1 for _ in f)
    for f,truth in [("distance-enrichment.tsv",len(seen)),("enrichment.tsv",len(thresholded))]:
        for row in table(a.benchmark/f):
            multiple=2 if row["Biosample"]=="all_matches" else 1
            if int(row["nCommonVariantsOverlappingEnhancers"])!=truth*multiple or int(row["nCommonVariants"])!=denominator*multiple:
                raise ValueError(("Background mismatch",f,truth,row))
    for name in ["recall.tsv","distance-recall.tsv"]:
        for row in table(a.benchmark/name):
            n,over,link=[int(row[k]) for k in ["total.variants","nVariantGenePairsOverlappingEnhancers","nVariantsOverlappingEnhancersCorrectGene"]]
            for expected,key in [(over/n,"recall.total"),(link/n,"recall.linking"),(link/over,"correctGene.ifOverlap")]:
                assert math.isclose(float(row[key]),expected,rel_tol=1e-12,abs_tol=1e-12)
    agg=next(r for r in table(a.benchmark/"enrichment.tsv") if r["Biosample"]=="all_matches")
    rep=next(r for r in table(a.benchmark/"recall.tsv") if r["Biosample"]=="all_matches")
    report["K562"]={"published_eQTL_count_fields_exact":nc,"genome_scope":"All autosomes, blood and spleen",
        "alternative_background":"1000 Genomes Phase 3, GRCh38, Ensembl release 115, biallelic rsID SNPs with 0.01 <= EUR_AF <= 0.99; source distal-noncoding mask.",
        "paper_background_sites":9746610,"public_comparison_background_after_distal_filter":denominator,"first_common_intersection_consumed_as_header":True,
        "unthresholded_distinct_background_overlaps":len(seen),"thresholded_distinct_background_overlaps":len(thresholded),
        "direct_bedtools_intersection_rows_including_header":count+1,
        "pooled_recall":float(rep["recall.linking"]),"pooled_correct_pairs":int(rep["nVariantsOverlappingEnhancersCorrectGene"]),"pooled_total_pairs":int(rep["total.variants"]),
        "public_comparison_pooled_enrichment":float(agg["enrichment"])}
    report["status"]="PASS"
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--bedtools",default="bedtools")
    for k in ["jar","expected","metrics","benchmark","background","bedtools-evidence","prepared","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
