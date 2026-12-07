"""Replay the two source distributions' genotype, summary and summary-generation benchmarks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

def relerr(expected, observed):
    return abs(observed-expected)/max(abs(expected),1e-300)

def compare_one(source, actual):
    with source.open() as a, actual.open() as b:
        left=csv.DictReader(a,delimiter="\t")
        right=csv.DictReader(b,delimiter="\t")
        if set(left.fieldnames)!=set(right.fieldnames):
            raise ValueError(f"{actual.name} headers differ: {left.fieldnames}, {right.fieldnames}")
        count=labels=nonfinite=0
        largest=scaled=0.
        nrows=0
        from itertools import zip_longest
        for i,(x,y) in enumerate(zip_longest(left,right),1):
            if x is None or y is None: raise ValueError(f"{actual.name} rows differ at {i}")
            nrows+=1
            for key in left.fieldnames:
                vx,vy=x[key],y[key]
                if key in ("id","test","type"):
                    if vx!=vy:raise ValueError(f"{actual.name} label row {i}: {key}")
                    labels+=1
                    continue
                try:
                    fx,fy=(float("nan") if value in ("NA","NaN") else float(value) for value in (vx,vy))
                except ValueError:
                    if vx!=vy: raise ValueError(f"{actual.name} label row {i}: {key}: {vx} != {vy}")
                    labels+=1
                    continue
                if not math.isfinite(fx) or not math.isfinite(fy):
                    if not ((math.isnan(fx) and math.isnan(fy)) or fx==fy):
                        raise ValueError(f"{actual.name} nonfinite row {i} column {key}")
                    nonfinite+=1
                    continue
                err=abs(fx-fy)
                scale=relerr(fx,fy)
                largest=max(largest,err);scaled=max(scaled,scale);count+=1
                # Preserve tail-area comparisons. LD cancellations permit floating-point absolute error.
                if not math.isclose(fx,fy,rel_tol=2e-10,abs_tol=(1e-300 if key in ("p","pval") else 2e-12)):
                    raise ValueError(f"{actual.name} row {i} {key}: {vx} != {vy}")
    if not nrows:raise ValueError("Empty result "+actual.name)
    return dict(table=actual.name,rows=nrows,numeric=count,labels=labels,nonfinite=nonfinite,max_absolute_error=largest,max_relative_error=scaled)

def paired(job):
    base,scratch,jar,runtime,release,case,name,kind=job
    data=base/release/case
    config=json.loads((data/"case.json").read_text())
    out=scratch/release/case/name
    out.parent.mkdir(parents=True,exist_ok=True)
    argv=["java","-jar",str(jar),"allelic-series","original-"+kind,"--release",release,"--r-library",str(runtime/release/"library"),"--rscript","/usr/bin/Rscript","--seed","204","--out",str(out)]
    if kind=="summary":
        inp=data/("input-without-maf.tsv" if name in ("independent","ld_only") else "input.tsv")
        argv+=["--input",str(inp)]
        if name not in ("independent","maf_only"):argv+=["--ld",str(data/"ld.tsv")]
        weights=config["weights"]
        if name=="alternative":weights=[1,4,9]
        if name=="tuned":
            weights=[1,3,7]
            argv+=["--eps",".75","--lambda",".9,1.1,1.25","--pval-weights",".3,.2,.5"]
        argv+=["--weights",",".join(map(str,weights))]
    else:
        for item in ("annotations","genotypes","phenotypes","covariates"):
            argv+=["--"+item,str(data/(item+".tsv"))]
        if kind=="genotype":argv+=["--weights",",".join(map(str,config["weights"]))]
    record=dict(release=release,case=case,profile=name,operation="original-"+kind)
    if not out.exists():
        proc=subprocess.run(argv,capture_output=True,text=True)
        (out.parent/(name+".console")).write_text(proc.stdout+proc.stderr)
        if proc.returncode:raise ValueError(f"{release}/{case}/{name} exit {proc.returncode} (see console)")
    status=json.loads((out/"analysis-status.json").read_text())
    if status["status"] not in ("completed","completed-with-warnings"):raise ValueError(f"{release}/{case}/{name} {status}")
    src=data/name
    spec=([("pvals.tsv","pvalues.tsv"),("betas.tsv","betas.tsv")] if kind!="sumstats" else [("input.tsv","sumstats.tsv"),("ld.tsv","ld.tsv")])
    if kind=="genotype":spec.append(("counts.tsv","counts.tsv"))
    if kind=="sumstats":src=data
    if not (out/"original"/("sumstats.rds" if kind=="sumstats" else "fit.rds")).stat().st_size:raise ValueError("Empty original R object")
    record["tables"]=[compare_one(src/a,out/b) for a,b in spec]
    record["original_RDS_retained"]=True
    record["status"]=status["status"]
    print(release,case,name,record["status"],flush=True)
    return record

def check_r_objects(base,scratch,runtime,version):
    code=r"""
suppressPackageStartupMessages(library(AllelicSeries))
a<-commandArgs(trailingOnly=TRUE)
stopifnot(as.character(packageVersion("AllelicSeries"))==a[3])
dir<-file.path(a[2],a[3])
files<-list.files(dir,recursive=TRUE,pattern="\\.rds$")
stopifnot(length(files)==24L)
result<-lapply(files,function(rel){
   target<-readRDS(file.path(dir,rel))
   src<-sub("/original/","/",rel,fixed=TRUE)
   src<-sub("/sumstats/sumstats.rds","/sumstats.rds",src,fixed=TRUE)
   original<-readRDS(file.path(a[1],a[3],src))
   ok<-isTRUE(all.equal(original,target,check.attributes=TRUE,tolerance=1e-13))
   stopifnot(ok)
   list(path=rel,identical=identical(original,target),complete_object_equal=ok)
})
cat(jsonlite::toJSON(result,auto_unbox=TRUE))
"""
    env=dict(os.environ,R_LIBS_USER=str(runtime/version/"library"))
    return json.loads(subprocess.check_output(["/usr/bin/Rscript","--vanilla","-e",code,str(base),str(scratch),version],env=env))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("root","jar","runtime","scratch","out"):p.add_argument("--"+a,type=Path,required=True)
    p.add_argument("--workers",type=int,default=2);a=p.parse_args()
    jar_hash=hashlib.sha256(a.jar.read_bytes()).hexdigest()
    stamp=a.scratch/".artifact-sha256"
    if a.scratch.exists() and not stamp.is_file():raise ValueError("Use a new benchmark output directory")
    a.scratch.mkdir(parents=True,exist_ok=True)
    if stamp.is_file() and stamp.read_text().strip()!=jar_hash:raise ValueError("Use a fresh directory for a new JAR")
    stamp.write_text(jar_hash+"\n")
    jobs=[]
    for case_dir in sorted(a.root.glob("*/*/case.json")):
        config=json.loads(case_dir.read_text());v=config["release"];case=case_dir.parent.name
        profiles=[(n,"summary") for n in config["summary_profiles"]]+[("sumstats","sumstats")]
        if config["genotype_fit"]:profiles.append(("genotype","genotype"))
        jobs += [(a.root,a.scratch,a.jar,a.runtime,v,case,n,k) for n,k in profiles]
    if len(jobs)!=48:raise ValueError(f"Expected 48 genuine paired calls; found {len(jobs)}")
    def safe(job):
        try:return paired(job)
        except Exception as e:
            print("FAIL",job[4:],str(e),flush=True)
            return dict(release=job[4],case=job[5],profile=job[6],error=str(e))
    with ThreadPoolExecutor(max_workers=a.workers) as executor:records=list(executor.map(safe,jobs))
    failures=[r for r in records if "error" in r]
    tables=[t for r in records for t in r.get("tables",[])]
    objects={} if failures else {v:check_r_objects(a.root,a.scratch,a.runtime,v) for v in ("0.1.1.2","0.1.1.5")}
    obj=dict(original_objects=objects,status="FAIL" if failures else "PASS",jar_sha256=jar_hash,calls=len(records),failed=len(failures),tables=len(tables),
             numeric_values=sum(t["numeric"] for t in tables),labels=sum(t["labels"] for t in tables),nonfinite=sum(t["nonfinite"] for t in tables),
             max_absolute_error=max((t["max_absolute_error"] for t in tables),default=0.),comparisons=records)
    a.out.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    if failures:raise SystemExit(1)
