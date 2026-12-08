"""Inspect installed scientific modules against PyPI and documented paper Git snapshots."""
import ast
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import urllib.request
from original_references import save,sha

PINS={"release_source":"1aed0ffaf2464b1af7e2abd508e4f144262ed82a",
      "paper_notebook_submodule":"47b42f52e303d97e9bf16ba19787851cf44e1dc5",
      "zenodo_12561242":"e52a22962699c9e79337a3e6959ae271ee9ec3c3"}
MODULES=["annotation.py","preprocessing.py","_utils.py","algorithms/__init__.py"]+["algorithms/_"+n+".py" for n in "onclass rf svm scanvi scvi celltypist bbknn scanorama".split()]

def main(d):
    prefix=Path.home()/".local/opt/omicsmatic/popv/0.2.2"
    python=prefix/"bin/python"
    query="""import importlib.metadata as m,json,platform,sys
n=['popv','scvi-tools','scikit-learn','tensorflow-cpu','torch','anndata','scanpy','onclass','celltypist','networkx','bbknn','scanorama']
print(json.dumps(dict(python=platform.python_version(),application_versions={k:m.version(k) for k in n},source=str(next(iter(m.distribution('popv').locate_file('popv').parents))))))"""
    state=json.loads(subprocess.check_output([python,"-c",query],text=True))
    libs=Path(state.pop("source"))/"popv"
    tree=d/"popv-0.2.2"
    with tarfile.open(d/"popv-0.2.2.tar.gz") as t:
        for k in MODULES:
            assert sha(libs/k)==hashlib.sha256(t.extractfile("popv-0.2.2/popv/"+k).read()).hexdigest()
    def compare(item):
        name,pin,path=item
        url="https://raw.githubusercontent.com/YosefLab/PopV/"+pin+"/popv/"+path
        return name,path,hashlib.sha256(urllib.request.urlopen(url).read()).hexdigest()
    versions={k:{"installed_pypi":sha(libs/k)} for k in MODULES}
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        for name,path,digest in pool.map(compare,[(name,pin,k) for name,pin in PINS.items() for k in MODULES]):
            versions[path][name]=digest
    assert all(v["release_source"]==v["installed_pypi"] for v in versions.values())
    assert "MIT License" in (tree/"LICENSE").read_text()
    env=dict(os.environ,CUDA_VISIBLE_DEVICES="",TF_CPP_MIN_LOG_LEVEL="3",OMP_NUM_THREADS="1")
    subprocess.run([python,"-c","import popv; assert popv.__version__=='0.2.2'"],check=True,env=env)
    restored=subprocess.check_output([python,"-m","pip","freeze","--all"],text=True)
    assert restored==(d/"original_requirements.txt").read_text()
    save(d/"ORIGINAL-RUNTIME.json",dict(status="PASS",license="MIT",source_release="0.2.2",**state,
        modules=versions,source_commits=PINS,lock_sha256=sha(d/"original_requirements.txt"),lock_distributions=len(restored.splitlines()),
        prefix="$HOME/.local/opt/omicsmatic/popv/0.2.2",pip_source_sha256=sha(d/"popv-0.2.2.tar.gz"),
        limits=["The historical CPU environment uses Python 3.9.7, torch 2.0.1+cpu, tensorflow-cpu 2.13.0 and the paper's scVI-tools 1.0.3/scikit-learn 0.24.2.",
                "The paper lock uses importlib-metadata 7.0.1 even though the popV distribution declares 4.2.0. The qualification used the paper version.",
                "The paper's notebook submodule and Zenodo source are different software snapshots."]))
if __name__=="__main__":main(Path(sys.argv[1]))
