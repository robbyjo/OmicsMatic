"""Install the paper's AutoComplete 1.0.0 and its pinned CPU runtime into a private Windows directory."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile

RECORD="https://zenodo.org/api/records/8243106/files/"
SOURCE={
    "dataset.py": "6e8372d16034b2eb9b1e87d1910e4159fdd15474fd3f19ad8d00eae79fbc6fa4",
    "requirements.txt": "110b315142c9e5a5d429dee8274266b74dc5d22b81b2bf2089fa41e0cd41c679",
    "fit.py": "82a715ef640570aaa070f186b4c783b50166c53060c238f7b80fc4c71a4a372f",
    "ac.py": "b78832f546c19d57f1f9bfed1431ef263ea55f46a83fe39ec9e1d822ec1d78e1"
}
PYTHON_URL="https://api.nuget.org/v3-flatcontainer/python/3.9.13/python.3.9.13.nupkg"
PYTHON_SHA="df29f99c9cf508eda80e878e2795c50ec94431db8d5396a5e455381af593daf4"
WHEELS={
    "torch":("1.8.1","torch-1.8.1-cp39-cp39-win_amd64.whl","dac4d10494e74f7e553c92d7263e19ea501742c4825ddd26c4decfa27be95981"),
    "pandas":("1.2.4","pandas-1.2.4-cp39-cp39-win_amd64.whl","2b063d41803b6a19703b845609c0b700913593de067b552a8b24dd8eeb8c9895"),
    "numpy":("1.20.3","numpy-1.20.3-cp39-cp39-win_amd64.whl","6690080810f77485667bfbff4f69d717c3be25e5b11bb2073e76bb3f578d99b4"),
    "typing-extensions":("3.10.0.2","typing_extensions-3.10.0.2-py3-none-any.whl","f1d25edafde516b146ecd0613dabcc61409817af4766fbbcfb8d1ad4ec441a34"),
    "pytz":("2021.1","pytz-2021.1-py2.py3-none-any.whl","eb10ce3e7736052ed3623d49975ce333bcd712c7bb19a58b9e2089d4057d0798"),
    "python-dateutil":("2.8.2","python_dateutil-2.8.2-py2.py3-none-any.whl","961d03dc3453ebbc59dbdea9e4e11c5651520a876d0f4db161e8674aae935da9"),
    "six":("1.16.0","six-1.16.0-py2.py3-none-any.whl","8abb2f1d86890a2dfb989f9a77cfcfd3e47c2a354b01111771326f8aa26e0254"),
}

def digest(path):
    with path.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


def fetch(url,path,expected):
    with urlopen(url,timeout=120) as stream,path.open("xb") as out:
        shutil.copyfileobj(stream,out)
    if digest(path)!=expected:raise ValueError("SHA-256 differs for "+path.name)


def check(root):
    for n,h in SOURCE.items():
        if digest(root/"source"/n)!=h:raise ValueError("Archived source differs: "+n)
    probe="import importlib.metadata as m,json,sys,torch,pandas,numpy; print(json.dumps([sys.version_info[:3],{p:m.version(p) for p in "+repr(list(WHEELS))+"}]))"
    output=subprocess.check_output([str(root/"tools/python.exe"),"-I","-B","-c",probe],text=True,timeout=60)
    version,packages=json.loads(output)
    if version!=[3,9,13] or packages!={p:v[0] for p,v in WHEELS.items()}:raise ValueError("Scientific runtime versions differ")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--environment",required=True,type=Path);p.add_argument("--report",required=True,type=Path)
    p.add_argument("--allow-install",action="store_true")
    a=p.parse_args();env=a.environment.resolve();report=a.report.resolve()
    if env==report or env in report.parents or report in env.parents:p.error("Use separate environment and report directories.")
    report.mkdir(parents=True,exist_ok=True)
    result={"source":"https://doi.org/10.5281/zenodo.8243106","source_license":"CC BY 4.0","environment":str(env)}
    try:
        if (env/".omicsmatic-autocomplete.json").is_file():
            check(env);result["status"]="available"
        elif env.exists():raise ValueError("Existing unmanaged environment. Choose a new directory.")
        elif not a.allow_install:raise ValueError("Installation was not enabled.")
        elif sys.platform!="win32" or platform.machine().lower() not in ("amd64","x86_64"):raise ValueError("This installer supports Windows x64.")
        else:
            env.parent.mkdir(parents=True,exist_ok=True)
            with TemporaryDirectory(dir=env.parent,prefix=".autocomplete-install-") as t:
                temp=Path(t);runtime=temp/"runtime";runtime.mkdir()
                archive=temp/"python.nupkg";fetch(PYTHON_URL,archive,PYTHON_SHA)
                with ZipFile(archive) as z:
                    for entry in z.infolist():
                        if entry.filename.startswith("tools/"):z.extract(entry,runtime)
                scriptdir=runtime/"source";scriptdir.mkdir()
                for n,h in SOURCE.items():fetch(RECORD+n+"/content",scriptdir/n,h)
                wheels=[]
                for name,(version,filename,expected) in WHEELS.items():
                    meta=json.load(urlopen("https://pypi.org/pypi/"+name+"/"+version+"/json",timeout=45))
                    artifact=next(f for f in meta["urls"] if f["filename"]==filename and f["digests"]["sha256"]==expected)
                    wheel=temp/filename;fetch(artifact["url"],wheel,expected);wheels.append(str(wheel))
                subprocess.run([str(runtime/"tools/python.exe"),"-I","-B","-m","pip","--isolated","--disable-pip-version-check","install","--no-index","--no-deps","--no-cache-dir","--no-compile",*wheels],check=True,timeout=300)
                check(runtime)
                (runtime/".omicsmatic-autocomplete.json").write_text(json.dumps(dict(source=SOURCE,python_sha256=PYTHON_SHA,wheels=WHEELS),indent=2),encoding="utf8")
                runtime.rename(env)
            result["status"]="installed"
        result["action"]="Supply this directory with --runtime to autocomplete."
    except (OSError,ValueError,KeyError,StopIteration,subprocess.SubprocessError) as e:
        result.update(status="skipped-dependency-unavailable",error=str(e),action="Where permitted, run this installer on Windows x64 with --allow-install and a new environment path. Otherwise skip training. An exported numeric model can still be applied in Java.")
    (report/"dependency-status.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    skipped=result["status"].startswith("skipped")
    (report/"WARNINGS.md").write_text(("# AUTOCOMPLETE TRAINING SKIPPED\n\n"+result["error"]+"\n\n" if skipped else "# AutoComplete runtime available\n\n")+result["action"]+"\n",encoding="utf8")
    print(json.dumps(result));return 3 if skipped else 0


if __name__=="__main__":raise SystemExit(main())
