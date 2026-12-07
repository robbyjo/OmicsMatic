"""Run a fresh packaged COAST-SS on each admissible study family and capture the actual exit code."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import os
import subprocess


def run(args, infile):
    gene=infile.parent.name
    trait=infile.parent.parent.name
    result=[]
    for op in args.operations:
        out=args.out/op/trait/gene
        cmd=[args.java,"-Xmx256m","-jar",str(args.jar),"allelic-series",op,"--input",str(infile),
             "--ld",str(infile.parent/"ld.tsv"),"--out",str(out)]
        if op=="original-summary":cmd.extend(["--r-library",str(args.library),"--release",args.release,"--rscript",args.rscript])
        out.parent.mkdir(parents=True,exist_ok=True)
        call=subprocess.run(cmd,capture_output=True,text=True,env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})
        if call.stderr or call.stdout:
            (out.parent/(gene+".log")).write_text(call.stdout+call.stderr)
        result.append(dict(trait=trait,gene=gene,operation=op,exit_code=call.returncode))
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["input","jar","library","out"]:p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--operations",nargs="+",choices=["summary","original-summary"],default=["summary","original-summary"])
    p.add_argument("--release",default="0.1.1.2")
    p.add_argument("--java",default="java");p.add_argument("--rscript",default="/usr/bin/Rscript")
    p.add_argument("--workers",type=int,default=4)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    paths=sorted(args.input.glob("*/*/sumstats.tsv"))
    with ThreadPoolExecutor(max_workers=args.workers) as pool: reports=list(pool.map(lambda f:run(args,f),paths))
    (args.out/"statuses.json").write_text(json.dumps(sum(reports,[]),indent=2)+"\n")
