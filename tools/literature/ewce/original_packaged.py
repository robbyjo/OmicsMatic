"""Replay the seven external EWCE original controls through a project JAR."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess

CASES=("vignette","vignette-10k","gc","microglia","astrocytes","human","schizophrenia-level2")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",required=True,type=Path)
    p.add_argument("--r-library",required=True,type=Path)
    p.add_argument("--hub-cache",required=True,type=Path)
    p.add_argument("--original",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--workers",type=int,default=3)
    a=p.parse_args(); jar=a.jar.resolve(strict=True);original=a.original.resolve(strict=True);out=a.out.absolute()
    out.mkdir(exist_ok=False,parents=True)
    env=dict(os.environ,EXPERIMENT_HUB_CACHE=str(a.hub_cache.resolve(strict=True)),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    def run(case):
        src=original/case
        args=["java","-jar",str(jar),"ewce","run","--ctd",str(src/"ctd.rds"),"--hits",str(src/"hits.txt"),
              "--seed","1234","--reps","10000" if case=="vignette-10k" else "100","--level","2" if case=="schizophrenia-level2" else "1",
              "--ctd-species","human" if case=="human" else "mouse","--genes-species","human",
              "--cores","1","--r-library",str(a.r_library.resolve()),"--rscript","/usr/bin/Rscript","--out",str(out/case)]
        if case=="human":args+=["--background",str(src/"background.txt")]
        if case=="gc":args+=["--gene-size-control","true","--local-hub","true"]
        if case in {"microglia","astrocytes"}:args+=["--controlled-celltype","microglia" if case=="microglia" else "astrocytes_ependymal"]
        with (out/(case+".log")).open("wb") as f: subprocess.run(args,check=True,env=env,stdout=f,stderr=subprocess.STDOUT)
    with ThreadPoolExecutor(max_workers=a.workers) as pool:list(pool.map(run,CASES))


if __name__=="__main__":
    main()
