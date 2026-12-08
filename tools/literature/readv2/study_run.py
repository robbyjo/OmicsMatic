"""Run one complete source or native three-cohort analysis in a fresh directory."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
from study_prepare import COHORTS

def run(root,out,block,jar,python,source):
    out.mkdir(parents=False,mode=0o700)
    for group in COHORTS:
        cohort=root/"panels"/group
        if jar:
            command=["java","-Xmx3g","-jar",str(jar.resolve()),"readv2","kinship","--bfile",str((cohort/"panel").resolve()),
                     "--out",str((out/group).resolve()),"--window-size",str(block),"--norm-method","median"]
            cwd=out
        else:
            cwd=out/group;cwd.mkdir(mode=0o700)
            for ext in ("bed","bim","fam"):
                shutil.copyfile(cohort/("panel."+ext),cwd/("panel."+ext))
            command=[str(python.absolute()),"-u","-B",str(source.resolve()),"-i","panel","--window_size",str(block)]
        env=dict(os.environ,MPLBACKEND="Agg",PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1")
        with (out/(group+".log")).open("xb") as log:
            subprocess.run(command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,env=env,check=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("out",type=Path);p.add_argument("--block-bp",type=int,default=50000000)
    p.add_argument("--jar",type=Path);p.add_argument("--python",type=Path);p.add_argument("--source",type=Path)
    a=p.parse_args()
    if bool(a.jar)==bool(a.python and a.source):p.error("Specify either --jar or both --python and --source")
    run(a.root,a.out,a.block_bp,a.jar,a.python,a.source)
