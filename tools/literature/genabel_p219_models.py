#!/usr/bin/env python3
"""Run prespecified GSE90124 fits. Keep donor-level results in the study directory."""
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def cases(cohort):
    for name in cohort["selected"]:
        yield name, "full", "free", "pedigree"
        yield name, "age-bmi", "free", "pedigree"
    for name in cohort["specified"]:
        if name in cohort["selected"]:
            yield name, "full", "0.4", "pedigree"
    yield "cg01543583", "full", "0.4", "unrelated"
    yield "cg01543583", "full", "0", "pedigree"


def key(a):
    return "-".join(a)


def run_jobs(args):
    p = args.study.resolve()
    caseset = list(cases(json.loads((p/"P219-SKIN-COHORT.json").read_text())))
    results = p/args.route
    results.mkdir(exist_ok=False)
    logs = results/"logs"
    logs.mkdir()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               LC_ALL="C", PYTHONDONTWRITEBYTECODE="1")
    def worker(model):
        trait, design, fixed, relation = model
        out = results/key(model)
        ph = str(p/"inputs"/"phenotypes.tsv")
        phi = str(p/"inputs"/(relation+".tsv"))
        if args.route == "stock":
            cmd = [args.rscript,"--vanilla",str(args.scripts/"genabel_p219_direct.R"),ph,phi,
                   trait,fixed,str(out),args.r_library,design]
        elif args.route == "blocks":
            cmd = [sys.executable,"-B",str(args.scripts/"genabel_p219_blocks.py"),ph,phi,trait,
                   fixed,str(out),"--design-type",design]
        else:
            op = "polygenic-original" if args.route == "adapter" else "polygenic"
            cmd = [args.java,"-Xmx1g","-jar",args.jar,"genabel",op,"--phenotypes",ph,
                   "--trait",trait,"--kinship",phi,"--covariates","age,bmi" if design == "age-bmi" else "age,bmi,chip,position",
                   "--out",str(out),"--no-log","--no-config"]
            if design == "full":
                cmd += ["--factors","chip,position"]
            if fixed != "free":
                cmd += ["--fix-h2",fixed]
            if args.route == "adapter":
                cmd += ["--rscript",args.rscript,"--r-library",args.r_library]
        before = time.monotonic()
        with (logs/(key(model)+".log")).open("wb") as f:
            rc = subprocess.run(cmd,stdout=f,stderr=f,env=env).returncode
        return dict(case=key(model), returncode=rc, seconds=round(time.monotonic()-before,3))
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        status = list(pool.map(worker,caseset))
    (results/"status.json").write_text(json.dumps(status,indent=2)+"\n")
    return 0 if all(r["returncode"] == 0 for r in status) else 1


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("route",choices=["blocks","stock","native","adapter"])
    cli.add_argument("study",type=Path)
    cli.add_argument("--scripts",type=Path,default=Path(__file__).resolve().parent)
    cli.add_argument("--rscript",default="Rscript")
    cli.add_argument("--r-library")
    cli.add_argument("--java",default="java")
    cli.add_argument("--jar")
    cli.add_argument("--workers",type=int,default=2)
    sys.exit(run_jobs(cli.parse_args()))
