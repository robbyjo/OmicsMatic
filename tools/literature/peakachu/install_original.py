#!/usr/bin/env python3
"""Install original Peakachu 2.3 and its trusted-model-compatible dependencies into a new Python 3.10 environment."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

WHEEL="peakachu-2.3-py3-none-any.whl"
URL="https://files.pythonhosted.org/packages/85/98/838732aa6e45451823760d9e794568df87aa2b286b25487c96089660153e/"+WHEEL
SHA="e1e1957dce2ba22aa29341428a1198d1316fdaf1bcea27080ac013bd8c0e69fa"
DEPS=["numpy==1.23.5","scipy==1.9.3","scikit-learn==1.1.2","joblib==1.2.0","pandas==1.5.3",
      "cooler==0.9.3","h5py==3.8.0","numba==0.56.4","llvmlite==0.39.1"]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--python",default="python3.10")
    p.add_argument("--directory",required=True,type=Path)
    p.add_argument("--wheel",type=Path,help="Verified original wheel for offline use")
    p.add_argument("--wheelhouse",type=Path,help="Local package index directory for all required dependencies")
    a=p.parse_args()
    dest=a.directory.resolve()
    if dest.exists():p.error("Use a new private directory.")
    version=subprocess.check_output([a.python,"-I","-c","import sys;print('.'.join(map(str,sys.version_info[:2])))"],text=True).strip()
    if version!="3.10":p.error("Supply a Python 3.10 interpreter to load the authors' scikit-learn 1.1.2 forests.")
    dest.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        wheel=Path(temp)/WHEEL
        if a.wheel:data=a.wheel.read_bytes()
        else:
            with urllib.request.urlopen(URL,timeout=60) as f:data=f.read()
        if hashlib.sha256(data).hexdigest()!=SHA:p.error("The original PyPI wheel SHA-256 differs from the pinned identity.")
        wheel.write_bytes(data)
        subprocess.run([a.python,"-m","venv",str(dest)],check=True)
        exe=dest/("Scripts/python.exe" if os.name=="nt" else "bin/python")
        command=[str(exe),"-m","pip","--disable-pip-version-check","install","--no-cache-dir"]
        if a.wheelhouse:command+=["--no-index","--find-links",str(a.wheelhouse.resolve())]
        subprocess.run([*command,*DEPS,str(wheel)],check=True)
        check="import cooler,sklearn,peakachu,h5py,numba;from importlib.metadata import version;assert version('peakachu')=='2.3' and sklearn.__version__=='1.1.2'"
        subprocess.run([str(exe),"-I","-c",check],check=True)
        freeze=subprocess.check_output([str(exe),"-m","pip","freeze"],text=True)
        (dest/"peakachu-dependencies.txt").write_text(freeze.replace(str(wheel),"verified-original-wheel"),encoding="utf8")
    print("Use --python",exe)
if __name__=="__main__":
    main()
