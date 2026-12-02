"""Install a locked StarDist CPU runtime in a new user-owned prefix. Exit 3 skips dependent work."""
import argparse
import hashlib
import json
import os
import platform
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from urllib.request import Request, urlopen
import venv

HERE=Path(__file__).resolve().parent
PIP_HASH="9655943313a94722b7774661c21049070f6bbb0a1516bf02f7c8d5d9201514cd"
OLD_WRAPPER="https://files.pythonhosted.org/packages/b9/bf/897f85fcd106c262018d9129a4a26ba46299f04d9b505930c64a5edeaf45/bin2cell-0.3.0-py3-none-any.whl"
WRAPPER_HASH="82a88e0a1de654eac2b8ee3fb128728d43d5df9cb78db6dff70dfd5c61b0a972"

def checked(source, dest, sha):
    if isinstance(source,Path):
        stream=source.open("rb")
    else:
        stream=urlopen(Request(source,headers={"User-Agent":"OmicsMatic-StarDist/1"}),timeout=180)
    with stream, dest.open("xb") as f:
        shutil.copyfileobj(stream,f)
    with dest.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=sha:
            raise ValueError("Checksum mismatch for "+dest.name)

def install(args):
    if not args.allow_install:
        raise RuntimeError("Installation disabled. To run this analysis on a permitted host, pass --allow-install.")
    if platform.system()!="Linux" or platform.machine()!="x86_64" or sys.version_info[:2]!=(3,12):
        raise RuntimeError("Use Linux x86_64 with CPython 3.12 to install this CPU runtime.")
    inventory=json.loads(args.inventory.read_text())["files"]
    pins=HERE/"linux-cp312.lock"
    if not pins.is_file():
        raise FileNotFoundError(pins)
    root=args.prefix.absolute()
    root.mkdir()
    venv.EnvBuilder(with_pip=False).create(root)
    python=str(root/"bin/python")
    with tempfile.TemporaryDirectory(dir=root) as td:
        tmp=Path(td)
        with urlopen("https://pypi.org/pypi/pip/25.3/json",timeout=60) as resp:
            wheel=next(x for x in json.load(resp)["urls"] if x["filename"].endswith(".whl"))
        local=tmp/wheel["filename"]
        checked(wheel["url"],local,PIP_HASH)
        bootstrap=dict(os.environ,PYTHONPATH=str(local),PYTHONNOUSERSITE="1")
        subprocess.run([python,"-m","pip","--isolated","install","--no-cache-dir","--no-deps","--ignore-installed",str(local)],env=bootstrap,check=True)
        pip=[python,"-I","-m","pip","--isolated","install","--no-cache-dir","--no-deps"]
        subprocess.run(pip+["--require-hashes","--only-binary=:all:","--index-url","https://pypi.org/simple","-r",str(pins)],check=True)
        old=tmp/OLD_WRAPPER.rsplit("/",1)[-1]
        checked(OLD_WRAPPER,old,WRAPPER_HASH)
        subprocess.run(pip+["--target",str(root/"omicsmatic-wrappers"/"0.3.0"),str(old)],check=True)
    models=root/"omicsmatic-models"
    models.mkdir()
    for name in ("python_2D_versatile_he.zip","python_2D_versatile_fluo.zip","python_3D_demo.zip"):
        entry=inventory[name]
        source=args.archives/name if args.archives else entry["source"]
        checked(source,models/name,entry["sha256"])
    check_env=dict(os.environ, MPLCONFIGDIR=str(root/"mpl"),NUMBA_CACHE_DIR=str(root/"numba"),
                   KERAS_HOME=str(root/"keras"),TF_NUM_INTRAOP_THREADS="1",TF_NUM_INTEROP_THREADS="1")
    for edition in ("0.3.0","0.3.2"):
        check="import sys; from pathlib import Path; from importlib.metadata import version; "
        if edition=="0.3.0":
            check+="sys.path.insert(0,str(Path(sys.prefix)/'omicsmatic-wrappers'/'0.3.0')); "
        check+="import bin2cell; from stardist.models import StarDist2D,StarDist3D; assert version('bin2cell')=='"+edition+"'"
        subprocess.run([python,"-I","-c",check],env=check_env,check=True)
    return dict(status="ready",python=python,models=str(models),packages_sha256=hashlib.sha256(pins.read_bytes()).hexdigest())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--allow-install",action="store_true")
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True)
    p.add_argument("--archives",type=Path,help="Directory of the original verified model archives")
    p.add_argument("--inventory",type=Path,default=HERE/"../../../docs/literature/stardist/REFERENCE-GCS.json")
    a=p.parse_args()
    with a.report.open("x") as f:
        try:
            result=install(a)
            code=0
        except Exception as e:
            result=dict(status="skipped-dependency-unavailable",error=str(e),action="Skip this analysis. Review the installer error and rerun on a permitted Linux x86_64 CPython 3.12 host with a new writable prefix and report.")
            code=3
        json.dump(result,f,indent=2)
        f.write("\n")
    print(json.dumps(result),file=sys.stderr if code else sys.stdout)
    return code

if __name__=="__main__":
    raise SystemExit(main())
