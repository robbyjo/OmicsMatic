"""Install the qualified original release into a new user-owned virtual environment from its verified wheel."""
import argparse,hashlib,json,os,subprocess,sys,tempfile,urllib.request,venv
from pathlib import Path
def main():
    a=argparse.ArgumentParser();a.add_argument("--runtime-receipt",type=Path,required=True);a.add_argument("--wheel",type=Path,required=True);a.add_argument("--prefix",type=Path,required=True);x=a.parse_args();rec=json.loads(x.runtime_receipt.read_text());wheel=x.wheel.resolve();prefix=x.prefix.resolve()
    if prefix.exists() and any(prefix.iterdir()):raise SystemExit("Select a new or empty environment directory; preserve the active runtime.")
    if sys.version_info[:2]!=(3,12):raise SystemExit("Use a Python 3.12 interpreter for the validated numerical dependency set.")
    with wheel.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==rec["wheel_sha256"]
    venv.EnvBuilder(with_pip=False).create(prefix);py=prefix/"bin/python"
    with tempfile.TemporaryDirectory(prefix="hapne-install-") as st:
        tmp=Path(st);meta=json.load(urllib.request.urlopen("https://pypi.org/pypi/pip/25.1.1/json",timeout=60))
        pf=next(f for f in meta["urls"] if f["filename"].endswith(".whl"));pip=tmp/pf["filename"];urllib.request.urlretrieve(pf["url"],pip)
        with pip.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==pf["digests"]["sha256"]
        subprocess.run([py,"-m","pip","install","--no-cache-dir","--ignore-installed","pip==25.1.1"],env=dict(os.environ,PYTHONPATH=str(pip)),check=True)
        lock=tmp/"requirements.txt";lock.write_text("\n".join(k for k in rec["locked_packages"] if not k.lower().startswith("hapne=="))+"\n")
        subprocess.run([py,"-m","pip","install","--no-cache-dir","-r",lock,wheel],check=True)
    subprocess.run([py,"-I","-c","import hapne,importlib.metadata as m;assert m.version('hapne')=='1.20240807'"],check=True)
if __name__=="__main__":main()
