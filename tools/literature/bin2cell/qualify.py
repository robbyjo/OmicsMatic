"""Run registered study controls and independent direct comparisons from the restored references."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess

def main():
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path,help="New work area with references/ populated from the two GCS inventories")
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--python",type=Path,required=True)
    p.add_argument("--rscript",default="Rscript")
    a=p.parse_args()
    r=a.root.resolve()
    py=str(a.python.absolute())
    jar=str(a.jar.resolve(strict=True))
    scripts=Path(__file__).resolve().parent
    driver=scripts.parents[2]/"src/main/resources/org/jlinalg/omics/bin2cell_driver.py"
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",TF_NUM_INTRAOP_THREADS="1",TF_NUM_INTEROP_THREADS="1",
             MPLCONFIGDIR=str(r/"mpl"),NUMBA_CACHE_DIR=str(r/"numba"),KERAS_HOME=str(r/"keras"),CUDA_VISIBLE_DEVICES="-1")
    def invoke(*cmd):subprocess.run(list(map(str,cmd)),cwd=r,env=env,check=True)
    runs=r/"runs"
    runs.mkdir()
    for name,dest in [("HnE_TMA9.tif.gz","lung-slide.tif"),("filtered_feature_bc_matrix.h5.gz","lung-counts.h5"),("b2c_TMA9_mpp0.38_prob0.1_nms0.1.h5ad.gz","deposited-lung.h5ad")]:
        with gzip.open(r/"references"/("GSM9021740_"+name)) as i,(r/dest).open("xb") as o:shutil.copyfileobj(i,o,8<<20)
    invoke(py,"-B",scripts/"prepare_controls.py","references","controls")
    invoke(py,"-B",scripts/"prepare_lung.py",r)
    for case,acc in (("male","GSM8874474"),("female","GSM8874475"),("lung","GSM9021740")):
        base=r/"controls"/acc
        if case=="lung":
            shape=json.loads((base/"geometry.json").read_text())["array_shape"]
            args=["--profile","lung","--input",base/"full-frame.h5ad","--image",r/"lung-slide.tif","--array-shape",",".join(map(str,shape))]
        else:
            input_args=["--visium-dir",base/"square_002um"] if case=="female" else ["--input",base/"bins.h5ad"]
            args=["--profile","adrenal",*input_args,"--image",base/"image.png","--sample-map",base/"sample-map.tsv"]
        invoke("java","-Xmx3g","-jar",jar,"bin2cell","--python",py,"--out",runs/case,"--block-size",384,"--overlap",64,"--context",64,*args,"--no-config")
        invoke(py,"-B",scripts/"compare.py",r,case,acc)
        if case!="lung":
            invoke(a.rscript,"--vanilla",scripts/"compare_counts.R",r/("direct-"+case),runs/case/"results/cells-mex",base/"sample-map.tsv")
    invoke(py,"-B",scripts/"compare_deposit.py",r,driver)
    invoke(py,"-B",scripts/"compare_deposit.py",r,driver,"--region")
if __name__=="__main__":
    main()
