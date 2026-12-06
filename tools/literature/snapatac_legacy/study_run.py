"""Run the two original R study controls and the four public CLI comparisons in a new private workspace."""
import argparse
import os
from pathlib import Path
import subprocess

from study_references import hashfile

DEFAULT_NOTEBOOK_SHA = "5abc4d005a2dde9b88ff2355f29a35c3fffdcb5e6344f07ff7df5680c08d9ce4"


def run(root, name, args, env):
    if (root/name).exists():
        raise FileExistsError(root/name)
    with (root/(name+".log")).open("xb") as log:
        subprocess.run(list(map(str,args)),stdout=log,stderr=log,env=env,check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["study_root","references","jar","rscript"]:p.add_argument(name,type=Path)
    p.add_argument("--java",default="java")
    a=p.parse_args();src=Path(__file__).parent
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    j=[a.java,"-Xmx8g","-jar",a.jar,"snapatac"]
    nb=a.references/"P153-Xu-default.ipynb"
    assert hashfile(nb)==DEFAULT_NOTEBOOK_SHA
    for study,script,extra in [("P043","study_mouse_original.R",[]),("P153","study_k562_original.R",[nb])]:
        outname=study+("-direct" if study=="P043" else "-original")
        run(a.study_root,outname,[a.rscript,"--vanilla",src/script,a.study_root/(study+"-input"),*extra,a.study_root/outname],env)
    for study, mode in [("P043","diffusion"),("P153","links"),("P153","links-r"),("P153","links-pairs")]:
        data=a.study_root/(study+"-input");outname=study+"-final-"+mode
        cmd=j+[mode,"--matrix",data/"matrix.mtx","--features",data/"features.tsv","--cells",data/"cells.tsv","--out",a.study_root/outname]
        if mode in {"links-r","diffusion"}:
            cmd+=["--rscript",a.rscript,"--timeout-seconds","14400"]
        if mode=="diffusion":
            cmd+=["--eigs","10","--neighbors","15","--seed","10","--umap-dims","10"]
        else:
            cmd+=["--expression",data/"expression.tsv"]
            cmd+=(["--pairs",data/"pairs.tsv"] if mode=="links-pairs" else ["--windows",data/"windows.tsv"])
        run(a.study_root,outname,cmd,env)
