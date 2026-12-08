"""Replay the four study haploid population trajectories with the qualified historical backend and CLI."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess

SIZES={"Central":13,"Eastern":7,"Sasun":5,"Western":11}
SHA="93380a9155d594258c4c250d31c3fced268f3cc564c67498100ffc8a7bd5a1e9"


def main(a):
    root=a.root.resolve()
    jar=a.jar.resolve()
    with jar.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==SHA
    def fit(job):
        g,n,kind=job
        src=root/"cohorts"/g/"HIST"
        dst=root/(("primary" if kind=="direct" else "pack") if a.t_max==100 else (kind+"-125"))
        dst.mkdir(exist_ok=True)
        target=dst/g
        flags=["--sample-size",str(n),"--build","grch37","--u-min","0.03","--t-max",str(a.t_max),
               "--mode","regularised","--bootstraps","100","--seed","25180"]
        if kind=="direct":
            cmd=[a.python,"-I",a.original_direct,"fit",src,target,*flags]
            result=target/"HapNe/hapne.csv"
        else:
            cmd=["java","-Xmx1g","-jar",jar,"hapne-ibd","original","--python",a.python,"--histograms",src,"--out",target,*flags]
            result=target/"original/HapNe/hapne.csv"
        if result.is_file():return
        with (dst/(g+".log")).open("w") as log:
            subprocess.run(list(map(str,cmd)),stdout=log,stderr=subprocess.STDOUT,cwd=root,check=True)
    with ThreadPoolExecutor(8) as pool:list(pool.map(fit,[(g,n,k) for g,n in SIZES.items() for k in ["direct","packaged"]]))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for opt in ["root","jar","python","original-direct"]:p.add_argument("--"+opt,type=Path,required=True)
    p.add_argument("--t-max",choices=[100,125],type=int,default=125)
    main(p.parse_args())
