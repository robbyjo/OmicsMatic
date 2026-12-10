#!/usr/bin/env python3
"""Compare the packaged original R bridge with independently invoked scDist 1.1.5."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","library","work","receipt"):
        ap.add_argument("--"+key,required=True,type=Path)
    ap.add_argument("--rscript",default="Rscript")
    ap.add_argument("--java",default="java")
    args=ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    work=args.work.resolve()
    lib=args.library.resolve()
    jar=args.jar.resolve()
    env=dict(os.environ,R_LIBS_USER=str(lib),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    ref=Path(__file__).with_name("runtime_reference.R").resolve()
    r=[args.rscript,"--vanilla",str(ref)]
    java=[args.java,"-jar",str(jar),"scdist","fit-original"]
    def call(cmd,name,exit_code=0):
        with (work/(name+".log")).open("w") as f:
            cp=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=900)
        if cp.returncode != exit_code:
            raise RuntimeError(f"{name} returned {cp.returncode}; expected {exit_code}. Inspect {name}.log")
        return (work/(name+".log")).read_text()
    call([*r,"prepare",work],"prepare")
    common=["--metadata",work/"metadata.tsv","--clusters","type","--pcs","4","--min-cells","10",
            "--seed","123","--rscript",args.rscript,"--r-library",lib,"--export-loadings","true"]
    cases={}
    for mode in ("fixed","mixed","weighted","multi","continuous","dense","sparse"):
        call([*r,"fit",work,mode],"direct-"+mode)
        gp=work/("packaged-"+mode)
        effect="arm3" if mode=="multi" else "continuous" if mode=="continuous" else "arm"
        opts=["--condition",effect,*common]
        opts+=["--condition-type","numeric"] if mode=="continuous" else ["--reference","control"]
        opts+=["--expression-rds",work/(mode+".rds")] if mode in ("dense","sparse") else ["--expression",work/"expression.tsv"]
        if mode in ("mixed","weighted"):
            opts+=["--covariates","batch","--categorical","batch","--random-effects","donor"]
        if mode=="weighted":
            opts+=["--weights",work/"weights.tsv","--truncate","true"]
        call([*java,*opts,"--out",gp],"package-"+mode)
        check=call([*r,"check",work,mode],"check-"+mode)
        data=next(s.split() for s in check.splitlines() if s.startswith("VERIFIED "))
        warnings=(gp/"WARNINGS.md").read_text()
        if "cluster(s) omitted" not in warnings or mode=="multi" and "coefficient 2" not in warnings:
            raise ValueError("Missing source warning for "+mode)
        cases[mode]=dict(pc_rows=int(data[2]),gene_rows=int(data[3]),loading_rows=int(data[4]),
                         max_absolute_difference=float(data[5]),fitted_clusters=2,below_minimum_clusters=1,
                         fit_rds_compared=True,rows_sha256=digest(gp/"results.tsv"),
                         mixed=mode in ("mixed","weighted"),weights=mode=="weighted")
    results={}
    controls={"unmatched-cells":("expression.tsv","missing.tsv",2,"same cell IDs"),
              "unnamed-rds":("unnamed.rds","metadata.tsv",2,"cell names"),
              "nonmatrix-rds":("frame.rds","metadata.tsv",2,"numeric matrix"),
              "unknown-reference":("expression.tsv","metadata.tsv",2,"reference is absent"),
              "missing-library":("expression.tsv","metadata.tsv",3,"runtime_install.py"),
              "missing-interpreter":("expression.tsv","metadata.tsv",3,"runtime_install.py")}
    for key,(expr,meta,expected,message) in controls.items():
        dest=work/("fail-"+key)
        cmd=[*java,"--expression-rds" if expr.endswith(".rds") else "--expression",work/expr,
             "--metadata",work/meta,"--clusters","type","--condition","arm","--pcs","4","--out",dest,
             "--reference","not-a-level" if key=="unknown-reference" else "control",
             "--r-library",work/"absent-lib" if key=="missing-library" else lib,
             "--rscript",work/"absent-r" if key=="missing-interpreter" else args.rscript]
        call(cmd,"negative-"+key,expected)
        if message not in (dest/"WARNINGS.md").read_text() or (dest/"fit.rds").exists():
            raise ValueError("Unclear error status for "+key)
        results[key]=dict(exit_code=expected,action_confirmed=True,fit_withheld=True)
    receipt=dict(status="PASS",source_release="1.1.5",source_commit="a198d22a2121474f5b0ebe53f2bd3c7d56fabb84",
                 jar_sha256=digest(jar),reference_script_sha256=digest(ref),seed=123,
                 input="Author simCellType model, 64 genes and 92 simulated cells across 3 clusters",
                 oracle="Unmodified installed scDist, direct R fit, complete retained PC and gene arrays",
                 cases=cases,boundaries=results)
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
