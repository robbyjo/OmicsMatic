"""Verify release-documentation tables, independent measured-data values, and source test results."""
import argparse
import csv
from decimal import Decimal
import html
import json
import math
from pathlib import Path
import re
from statistics import fmean
from collections import Counter

RELEASES=("0.1.1.2","0.1.1.5")
def read(path):
    with path.open() as stream:return list(csv.DictReader(stream,delimiter="\t"))

def published(directory, source):
    text=html.unescape(re.sub(r"<[^>]*>","",source.read_text()))
    blocks=re.findall(r"(?m)^(?:#>|##) Effect Sizes:\n((?:(?:#>|##)[^\n]*\n?)+)",text)
    plan=([("vignette-three","full"),("vignette-three","independent"),("vignette-three","alternative"),("vignette-four","full")] if source.stem=="coast_ss" else [("vignette-genotype","genotype")])
    if len(blocks)!=(4 if source.stem=="coast_ss" else 2):raise ValueError("Unexpected released vignette layout")
    rows=[]
    for chunk,(data,profile) in zip(blocks,plan):
        groups={"betas":[], "pvals":[],"counts":[]}
        group="betas"
        for line in chunk.splitlines():
            fields=line[2:].strip().split()
            if fields==["P-values:"]:group="pvals"
            elif fields==["Counts:"]:group="counts"
            elif fields and fields[0].isdigit():groups[group].append(fields[1:])
        fields={"betas":["test","beta","se"],"pvals":["test","type","pval"],"counts":["anno","alleles","variants","carriers"]}
        record=dict(case=data,profile=profile,numeric_cells=0,label_cells=0,row_counts={})
        for group,printed in groups.items():
            if not printed:continue
            actual=read(directory/data/profile/(group+".tsv"))
            if len(actual)!=len(printed):raise ValueError(f"{group} row counts differ in {profile}")
            record["row_counts"][group]=len(printed)
            for row,expected in zip(actual,printed):
                for col,saved in zip(fields[group],expected,strict=True):
                    if col in ("test","type"):
                        if row[col]!=saved:raise ValueError("Published label differs")
                        record["label_cells"]+=1
                    else:
                        original=Decimal(saved)
                        tolerance=Decimal(0) if group=="counts" else abs(Decimal(1).scaleb(original.as_tuple().exponent))/2
                        if abs(Decimal(row[col])-original)>tolerance:raise ValueError(f"{source.stem} {data}/{profile} {col} expected {saved}, got {row[col]}")
                        record["numeric_cells"]+=1
        rows.append(record)
    return rows

def mouse(directory):
    table=read(directory/"genotypes.tsv");phenos={r["id"]:float(r["pheno"]) for r in read(directory/"phenotypes.tsv")}
    y=[phenos[t["id"]] for t in table];yb=fmean(y);n=len(y)
    snps=read(directory/"input.tsv")
    errors={};ref_ld=read(directory/"ld.tsv")
    def check(key,x,y,tol=3e-12):
        if not math.isclose(x,y,rel_tol=tol,abs_tol=(1e-300 if key=="p" else tol)):
            raise ValueError(f"Measured mouse {key}: independent {x} vs original {y}")
        agg=errors.setdefault(key,dict(cells=0,max_absolute_error=0.))
        agg["cells"]+=1;agg["max_absolute_error"]=max(agg["max_absolute_error"],abs(x-y))
    dosage={}
    for snp in snps:
        key=snp["id"];xs=[float(row[key]) for row in table];xb=fmean(xs)
        centered=[v-xb for v in xs];xx=math.fsum(v*v for v in centered);slope=math.fsum(x*(yy-yb) for x,yy in zip(centered,y))/xx
        se=math.sqrt(math.fsum((yy-yb-slope*x)**2 for x,yy in zip(centered,y))/((n-2)*xx))
        for stat,expected in (("beta",slope),("se",se),("maf",xb/2),("p",math.erfc(abs(slope/se)/math.sqrt(2)))):
            check(stat,expected,float(snp[stat]))
        dosage[key]=(centered,xx)
    for row in ref_ld:
        x,sx=dosage[row["id"]]
        for key,(z,sz) in dosage.items():
            check("ld",math.fsum(a*b for a,b in zip(x,z))/math.sqrt(sx*sz),float(row[key]))
    groups={}
    for snp in snps:groups.setdefault(snp["anno"],[]).append(snp["id"])
    for row in read(directory/"genotype"/"counts.tsv"):
        variants=groups[row["anno"]]
        carriers=[sum(float(r[v]) for v in variants) for r in table]
        for field,observed in [("alleles",sum(carriers)),("variants",len(variants)),("carriers",sum(c>0 for c in carriers))]:
            check("genotype_"+field,observed,float(row[field]),0)
    return dict(mice=n,marker_ids=list(dosage),independent_metrics=errors,
        individual_omnibus=float(read(directory/"genotype"/"pvals.tsv")[-1]["pval"]),
        summary_omnibus=float(read(directory/"full"/"pvals.tsv")[-1]["pval"]))

def main(root,out,source_tests):
    rows=[];suite=[]
    for v in RELEASES:
        bench=root/"bench"/v; src=root/"src"/v/"AllelicSeries"/"inst/doc"
        published_rows=published(bench,src/"coast_ss.html")+published(bench,src/"coast.html")
        conditions=Counter()
        for path in sorted(bench.glob("*/*/conditions.txt")):
            for line in path.read_text().splitlines():conditions[line]+=1
        rows.append(dict(release=v,printed_vignette_checks=published_rows,numeric_vignette_cells=sum(p["numeric_cells"] for p in published_rows),
                         measured_mouse=mouse(bench/"mouse"),direct_warnings=dict(conditions)))
        suite.append(json.loads((root/("test-"+v+".json")).read_text()))
        if any(suite[-1]["totals"][k] for k in ("failed","skipped","error","warning")):raise ValueError("Original test suite incomplete")
    source_tests.write_text(json.dumps(dict(status="PASS",suites=suite),indent=2)+"\n")
    out.write_text(json.dumps(dict(status="PASS",benchmarks=rows),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for fld in ("root","out","source-tests"):p.add_argument("--"+fld,type=Path,required=True)
    a=p.parse_args();main(a.root,a.out,a.source_tests)
