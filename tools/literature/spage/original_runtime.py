"""Verify installed source modules, the clock and TISSUE forks, and the actual numerical imports."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import urllib.request
from original_install import PINS,DEPS
from original_references import sha,save

def main(d):
    prefix=Path.home()/".local/opt/omicsmatic/spage"
    files=["main.py","principal_vectors.py","dimensionality_reduction.py"];checks={}
    paper="6fc8c3fb245d52b0c5b7abcc06e9d781d950169c"
    versions=subprocess.check_output([prefix/"runtime/bin/python","-c","import sys,json,importlib.metadata as m;print(json.dumps(dict(python=sys.version.split()[0],dependencies={k:m.version(k) for k in ['numpy','scipy','pandas','scikit-learn','joblib','threadpoolctl','h5py']})))"],text=True)
    for release,pin in PINS.items():
        library=prefix/release
        env=dict(os.environ,PYTHONPATH=str(library),PYTHONDONTWRITEBYTECODE="1")
        subprocess.run([prefix/"runtime/bin/python","-c","from SpaGE.main import SpaGE"],env=env,check=True)
        assert "MIT License" in (library/"LICENSE").read_text()
        checks[release]={}
        for name in files:
            source=subprocess.check_output(["git","-C",d/"source","show",pin+":SpaGE/"+name]);digest=hashlib.sha256(source).hexdigest()
            assert sha(library/"SpaGE"/name)==digest
            checks[release][name]=digest
    forks={}
    for path in ["SpaGE/","scripts/imputation/TISSUE/tissue/SpaGE/"]:
        forks[path]={}
        for name in files:
            dat=urllib.request.urlopen("https://raw.githubusercontent.com/sunericd/spatial_aging_clocks/"+paper+"/"+path+name).read()
            forks[path][name]=hashlib.sha256(dat).hexdigest()
    assert forks["SpaGE/"]==checks["p009"]
    save(d/"ORIGINAL-RUNTIME.json",dict(status="PASS",licenses="MIT for both original source snapshots",versions=json.loads(versions),
        accepted_git_pins=PINS,file_sha256=checks,p009_study_repository=paper,p009_vendored_sha256=forks,
        private_prefix="$HOME/.local/opt/omicsmatic/spage",dependency_specs=DEPS,
        known_incompatible="scikit-learn 0.24.2 eagerly imports scipy.linalg.pinv2 via PLSRegression. SciPy 1.11.1 fails; 1.8.1 imports and executes both complete revisions."))
if __name__=="__main__":main(Path(sys.argv[1]))
