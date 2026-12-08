"""Install the two authentic SpaGE snapshots and tested CPU dependencies."""
import argparse
from pathlib import Path
import os
import subprocess
import urllib.request

PINS={"upstream":"edd0fb7086eca791c6589020893eb4f034b195c7","p009":"7533cbf2275c3049561e8a17b9f7866e0e324743"}
DEPS="numpy==1.24.3 scipy==1.8.1 pandas==1.5.3 scikit-learn==0.24.2 joblib==1.3.2 threadpoolctl==3.2.0 python-dateutil==2.8.2 pytz==2023.3 six==1.15.0 h5py==3.9.0".split()
def main(prefix,py,stage):
    prefix.mkdir(parents=True,exist_ok=True);stage.mkdir(parents=True,exist_ok=True)
    target=prefix/"runtime/bin/python"
    if not target.exists():subprocess.run([py,"-m","venv",prefix/"runtime"],check=True)
    env=dict(os.environ,PIP_CACHE_DIR=str(stage/"pip-cache"),PIP_CERT="/etc/ssl/certs/ca-certificates.crt",PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([target,"-m","pip","install","--no-deps",*DEPS],env=env,check=True)
    for release,pin in PINS.items():
        root=prefix/release
        for f in ["LICENSE","SpaGE/main.py","SpaGE/principal_vectors.py","SpaGE/dimensionality_reduction.py"]:
            dst=root/f;dst.parent.mkdir(parents=True,exist_ok=True)
            expected=urllib.request.urlopen("https://raw.githubusercontent.com/tabdelaal/SpaGE/"+pin+"/"+f).read()
            if dst.exists():assert dst.read_bytes()==expected
            else:dst.write_bytes(expected)
        env["PYTHONPATH"]=str(root)
        subprocess.run([target,"-c","from SpaGE.main import SpaGE"],env=env,check=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--prefix",type=Path,required=True);p.add_argument("--python39",type=Path,required=True);p.add_argument("--stage",type=Path,required=True)
    a=p.parse_args();main(a.prefix,a.python39,a.stage)
