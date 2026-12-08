"""Build the private CPU runtime using the paper's historical Python package pins."""
import argparse
import os
import subprocess
import urllib.request
from pathlib import Path

PAPER = "https://raw.githubusercontent.com/YosefLab/popv-reproducibility/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26/reproducibility.yml"
SOURCE = "https://raw.githubusercontent.com/YosefLab/PopV/47b42f52e303d97e9bf16ba19787851cf44e1dc5"
def run(*cmd):
    subprocess.run(list(map(str,cmd)),check=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--python39",required=True,type=Path)
    p.add_argument("--prefix",required=True,type=Path)
    p.add_argument("--stage",required=True,type=Path)
    a=p.parse_args()
    py=a.prefix/"bin"/"python"
    a.stage.mkdir(parents=True,exist_ok=True)
    if not py.exists(): run(a.python39,"-m","venv",a.prefix)
    os.environ.update(PIP_DISABLE_PIP_VERSION_CHECK="1",PIP_CACHE_DIR=str(a.stage/"pip-cache"),PIP_CERT="/etc/ssl/certs/ca-certificates.crt")
    manifest=a.stage/"reproducibility.yml"
    if not manifest.exists(): urllib.request.urlretrieve(PAPER,manifest)
    lock=Path(__file__).with_name("original_requirements.txt")
    if not lock.is_file():
        raise FileNotFoundError("Restore original_requirements.txt beside this script")
    os.environ.update(LDSHARED="/usr/bin/g++ -shared -B/usr/bin/",CC="/usr/bin/gcc",
                      CXX="/usr/bin/g++",LDFLAGS="-fuse-ld=gold")
    install=[py,"-m","pip","install"]
    run(*install,"pip==24.0","wheel==0.45.1","setuptools==68.1.0")
    run(*install,"--no-deps","numpy==1.24.3","scipy==1.11.1","cython==0.29.36")
    run(*install,"--no-deps","-r",lock)
    ontology=a.prefix/"ontology"
    ontology.mkdir(exist_ok=True)
    for name in ["cl.obo","cl.ontology","cl.ontology.nlp.emb"]:
        dest=ontology/name
        if not dest.exists(): urllib.request.urlretrieve(SOURCE+"/ontology/"+name,dest)
    run(py,"-c","import popv; print(popv.__version__)")
if __name__ == "__main__":
    main()
