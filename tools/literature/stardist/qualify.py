"""Run the packaged profiles in a new runs/ directory and compare against independent upstream calls."""
import argparse
import json
import os
from pathlib import Path
import subprocess

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path,help="Prepared controls/ and pinned references/ directories")
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--python",type=Path,required=True,help="Locked private environment interpreter")
    a=p.parse_args()
    r=a.root.resolve()
    jar=a.jar.resolve(strict=True)
    python=a.python.absolute() # Preserve the venv path even when its interpreter is a symbolic link.
    runs=r/"runs"
    runs.mkdir()
    ref=r/"references"
    c=r/"controls"
    def run(case,profile,*arguments):
        subprocess.run(["java","-jar",str(jar),"stardist","--profile",profile,"--python",str(python),
                        "--out",str(runs/case),*map(str,arguments),"--no-config"],check=True)
    for sample,case in [("GSM8874474","adrenal-male"),("GSM8874475","adrenal-female")]:
        run(case,"adrenal-he","--image",c/(sample+"-0.5.png"),"--block-size",1024)
    run("lung-he","lung-he","--image",c/"GSM8874474-0.38.png","--block-size",768)
    run("lung-gex","lung-gex","--image",c/"fluorescence-8bit.png","--block-size",512)
    run("lung-gex-16bit","lung-gex","--image",ref/"img2d.tif","--block-size",512)
    raw=runs/"lung-gex-16bit"
    assert json.loads((raw/"results/summary.json").read_text())["objects"]==0
    assert "No objects were detected" in (raw/"WARNINGS.md").read_text()
    run("demo","volume","--image",ref/"img3d.tif","--models",ref)
    run("train","train-volume","--pairs",c/"pairs.tsv","--training-config",c/"config.json")
    run("custom","volume","--image",ref/"img3d.tif","--model-dir",runs/"train/results/model","--probability","0.2")
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",TF_NUM_INTRAOP_THREADS="1",
             TF_NUM_INTEROP_THREADS="1",MPLCONFIGDIR=str(r/"mpl"),NUMBA_CACHE_DIR=str(r/"numba"),
             KERAS_HOME=str(r/"keras"),CUDA_VISIBLE_DEVICES="-1")
    for script,extra in [("compare_training.py",[]),("compare.py",[str(r/"comparisons.json")])]:
        subprocess.run([str(python),"-B",str(Path(__file__).with_name(script)),str(r),*extra],env=env,check=True)

if __name__=="__main__":
    main()
