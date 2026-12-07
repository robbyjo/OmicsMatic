"""Compare P244's original R enrichment and ashr fits with packaged operations."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess


def table(path):
    with path.open() as raw:
        return list(csv.DictReader(raw,delimiter="\t"))


def numeric(x):
    if x in ("NA","NaN",""): return math.nan
    return float(x)


def difference(a,b):
    if a==b or math.isnan(a) and math.isnan(b):
        return 0.0
    if not math.isfinite(a) or not math.isfinite(b):
        raise ValueError(f"Different nonfinite values {a}, {b}")
    return abs(a-b)


def maxdiff(left,right,columns):
    if [r["id"] for r in left]!=[r["id"] for r in right]: raise ValueError("Row order or IDs differ")
    result={}
    for a,b in columns:
        ds=[difference(numeric(x[a]),numeric(y[b])) for x,y in zip(left,right)]
        result[a]=max(ds)
    return result


def ranked(left,right):
    detail={}
    for field in ["PositiveProb","lfsr","PosteriorMean"]:
        discordant=ties=0
        for i,j in itertools.combinations(range(len(left)),2):
            d=numeric(left[i][field])-numeric(left[j][field]); e=numeric(right[i][field])-numeric(right[j][field])
            if abs(d)<=1e-10:ties+=1
            elif d*e<=0:discordant+=1
        detail[field]={"unequal_pair_order_changes":discordant,"original_ties":ties}
    return detail


def main(args):
    with args.jar.open("rb") as raw:h=hashlib.file_digest(raw,"sha256").hexdigest()
    if h!=args.sha256:raise ValueError("Packaged JAR checksum mismatch")
    args.out.mkdir(parents=True)
    def run(op,input_path,target):
        command=["java","-jar",str(args.jar),"ashr",op,"--input",str(input_path),"--out",str(target)]
        if op=="original":
            command+=["--rscript",str(args.rscript),"--r-library",str(args.r_library)]
        subprocess.run(command,check=True)
    summary={}
    for family in ["platelet","panglao","enrichr"]:
        loc=args.out/family
        loc.mkdir()
        top=args.fits/(family+"-counts.tsv")
        run("fisher",top,loc/"fisher")
        rfish=table(args.fits/(family+"-fisher.tsv")); jfish=table(loc/"fisher/fisher.tsv")
        errors=maxdiff(rfish,jfish,[("fisher_OR","fisher_OR"),("fisher_p","fisher_p"),("lower","fisher_CI_lower"),
                                        ("upper","fisher_CI_upper"),("betahat","fisher_logOR"),("sebetahat","fisher_logOR_SE")])
        if max(errors.values()) > 1e-9:
            raise ValueError(f"Source Fisher statistics changed for {family}: {errors}")
        direct=table(args.fits/(family+"-ashr.tsv"))
        source_prior=table(args.fits/(family+"-prior.tsv"))
        valuecols=[k for k in direct[0] if k!="id"]
        table_report={"rows":len(rfish),"fisher_max_absolute_errors":errors,"comparisons":{}}
        for mode, filename in [("source-effects",args.fits/(family+"-input.tsv")),("native-fisher",loc/"fisher/effects.tsv")]:
            for op in ("fit","original"):
                outdir=loc/(mode+"-"+op)
                run(op,filename,outdir)
                actual=table(outdir/"results.tsv")
                d=maxdiff(direct,actual,[(c,c) for c in valuecols]);rank=ranked(direct,actual)
                refpath=outdir/("fitted-prior.tsv" if op=="fit" else "prior.tsv")
                prior=table(refpath)
                if len(prior)!=len(source_prior):raise ValueError("Different prior grid")
                p={key:max(difference(numeric(q[v]),numeric(r[key])) for q,r in zip(source_prior,prior))
                   for key,v in [("weight","pi"),("a","a"),("b","b")]}
                if max(d.values()) > 1e-9 or max(p.values()) > 1e-9:
                    raise ValueError(f"Numeric discrepancy: {family} {mode} {op}: {d}, {p}")
                if any(record["unequal_pair_order_changes"] for record in rank.values()):
                    raise ValueError(f"Changes in ranked numerical results: {family} {mode} {op} {rank}")
                table_report["comparisons"][mode+"-"+op]={"component_rows":len(prior),"decisions_compared":len(actual)*len(valuecols),
                         "max_absolute_error":d,"prior_max_absolute_error":p,"ranked":rank}
        summary[family]=table_report
    args.receipt.write_text(json.dumps({"status":"PASS","jar_sha256":h,"families":summary},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("fits","jar","r-library","out","receipt"):p.add_argument("--"+x,type=Path,required=True)
    p.add_argument("--rscript",type=Path,default=Path("/usr/bin/Rscript"))
    p.add_argument("--sha256",required=True)
    main(p.parse_args())
