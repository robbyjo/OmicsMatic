"""Install both unmodified original revisions and P009-era numerical dependencies in a private environment."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

DEPS="""numpy==1.22.4 pandas==1.5.1 scipy==1.9.3 scikit-learn==1.1.3 anndata==0.8.0 scanpy==1.9.1 squidpy==1.2.3
numba==0.55.2 llvmlite==0.38.1 matplotlib==3.6.2 networkx==2.8.8 dask==2022.10.2 dask-image==2022.9.0
xarray==2022.10.0 zarr==2.13.3 numcodecs==0.11.0 omnipath==1.0.5 leidenalg==0.9.1 igraph==0.10.6
scikit-image==0.19.3 statsmodels==0.13.5 tifffile==2022.10.10 umap-learn==0.5.3 h5py==3.8.0
joblib==1.2.0 threadpoolctl==3.1.0 fsspec==2022.11.0 matplotlib-scalebar==0.8.1
validators==0.20.0 requests==2.31.0 urllib3==1.26.20 session-info==1.0.0 pynndescent==0.5.8
imageio==2.25.1 boltons==23.0.0 setuptools<70""".split()

def main(d,prefix,py):
    prefix.mkdir(mode=0o700,parents=True,exist_ok=True);target=prefix/"runtime/bin/python"
    if not target.is_file():subprocess.run([py,"-m","venv",prefix/"runtime"],check=True)
    env=dict(os.environ,PIP_CACHE_DIR=str(d/"pip-cache"),PIP_CERT="/etc/ssl/certs/ca-certificates.crt",NUMBA_CACHE_DIR=str(d/"numba-cache"),PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([target,"-m","pip","install","pip==24.0","setuptools==68.2.2","wheel==0.41.3"],env=env,check=True)
    subprocess.run([target,"-m","pip","install","--prefer-binary",*DEPS],env=env,check=True)
    for name,src in [("p009",d/"paper/tissue"),("1.0.1",d/"wheel/tissue")]:
        dst=prefix/name/"tissue"
        shutil.copytree(src,dst,dirs_exist_ok=True)
        shutil.copyfile(d/"source/LICENSE",dst.parent/"UPSTREAM-LICENSE.txt")
        env["PYTHONPATH"]=str(dst.parent)
        subprocess.run([target,"-c","from tissue import main,downstream; import tissue;print(tissue.__version__)"],env=env,check=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--stage",type=Path,required=True);p.add_argument("--prefix",type=Path,required=True);p.add_argument("--python38",type=Path,required=True)
    a=p.parse_args();main(a.stage,a.prefix,a.python38)
