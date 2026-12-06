#!/usr/bin/env python3
"""Install and verify the original Allen mapper on a private Linux x86-64 academic runtime."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
from urllib.request import urlopen

COMMIT="d79f2a5a0780170be392da3ba0e7d0eb86a36238"
ARCHIVE_SHA="aad6e488481f3aad10f1bbf28d99a404b497f738f1f6e06547b79f45fb553812"
LICENSE_SHA="122c2f9f8be5d22a4e41cd7ea17968ae65b8f0a04a3b807a804f9aaf513091c8"
PIP_SHA="9655943313a94722b7774661c21049070f6bbb0a1516bf02f7c8d5d9201514cd"
SOURCE="https://codeload.github.com/AllenInstitute/cell_type_mapper/tar.gz/"+COMMIT


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def checked_download(url,path,expected):
    with urlopen(url,timeout=180) as src,path.open("xb") as dest:
        shutil.copyfileobj(src,dest,length=2**20)
    if digest(path)!=expected:raise ValueError("Upstream file SHA-256 changed: "+str(path))


def inspect(archive):
    import cell_type_mapper
    root=Path(cell_type_mapper.__file__).parent
    members={}
    license_found=False
    with tarfile.open(archive) as tar:
        for item in tar:
            if not item.isfile():continue
            if item.name.split("/",1)[1]=="LICENSE.txt":
                with tar.extractfile(item) as f:license_found=hashlib.file_digest(f,"sha256").hexdigest()==LICENSE_SHA
            if "/src/cell_type_mapper/" not in item.name:continue
            name=item.name.split("/src/cell_type_mapper/",1)[1]
            with tar.extractfile(item) as f:members[name]=hashlib.file_digest(f,"sha256").hexdigest()
    actual={p.relative_to(root).as_posix():digest(p) for p in root.rglob("*") if p.is_file() and p.suffix!=".pyc"}
    if not license_found or actual!=members:raise ValueError("Allen software files or release license differ from the original archive")
    packages={d.metadata["Name"]:d.version for d in importlib.metadata.distributions()}
    if cell_type_mapper.__version__!="1.5.5":raise ValueError("Unexpected mapper release")
    subprocess.run([sys.executable,"-m","cell_type_mapper.cli.from_specified_markers","--help"],
                   check=True,stdout=subprocess.DEVNULL)
    return {"status":"PASS","release":"1.5.5","source_commit":COMMIT,"source":SOURCE,"source_archive_sha256":ARCHIVE_SHA,
            "license":"Allen Institute Software License, BSD 2-Clause plus a noncommercial condition. Commercial use and commercial redistribution require written permission.",
            "license_sha256":LICENSE_SHA,"source_modules_and_data_files":len(members),
            "source_file_sha256":members,"python":platform.python_version(),"platform":platform.system()+" "+platform.machine(),
            "packages":dict(sorted(packages.items())),"entrypoint":"cell_type_mapper.cli.from_specified_markers"}


def install(args,archive,tmp):
    if not args.allow_install or not args.allow_download:
        raise PermissionError("Private installation needs --allow-install and --allow-download. Otherwise use --verify with an installed original academic runtime.")
    if args.prefix.exists():raise ValueError("Select a fresh private prefix. Existing runtimes are preserved.")
    if not args.expected:raise FileNotFoundError("Supply the qualified RUNTIME.json using --expected to restore the numerical dependencies.")
    expected=json.loads(args.expected.read_bytes())
    if expected["source_archive_sha256"]!=ARCHIVE_SHA:raise ValueError("Expected runtime release mismatch")
    pyversion=subprocess.check_output([str(args.python),"-c","import platform;print(platform.python_version())"],text=True).strip()
    if pyversion!=expected["python"]:raise FileNotFoundError(f"Provide Python {expected['python']} with --python for this qualified runtime.")
    args.prefix.mkdir(parents=True,mode=0o700)
    env=args.prefix/"env"; py=env/"bin/python"
    subprocess.run([args.python,"-m","venv","--without-pip",env],check=True)
    with urlopen("https://pypi.org/pypi/pip/25.3/json",timeout=45) as src: release=json.load(src)
    artifact=next(r for r in release["urls"] if r["filename"]=="pip-25.3-py3-none-any.whl" and r["digests"]["sha256"]==PIP_SHA)
    wheel=tmp/artifact["filename"];checked_download(artifact["url"],wheel,PIP_SHA)
    pip=[py,"-m","pip","install","--disable-pip-version-check","--no-cache-dir"]
    subprocess.run([*pip,"--no-deps",wheel],env={**os.environ,"PYTHONPATH":str(wheel)},check=True)
    packages=[name+"=="+version for name,version in expected["packages"].items() if name.lower().replace("-","_") not in ("cell_type_mapper","pip")]
    subprocess.run([*pip,*packages,archive],check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=lambda s:Path(s).absolute())
    p.add_argument("--prefix",required=True,type=lambda s:Path(s).absolute())
    p.add_argument("--python",type=Path,default=Path(sys.executable))
    p.add_argument("--expected",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--allow-install",action="store_true")
    p.add_argument("--allow-download",action="store_true")
    a=p.parse_args()
    if platform.system()!="Linux" or platform.machine()!="x86_64":raise FileNotFoundError("Use a Linux x86-64 host for this original runtime.")
    with tempfile.TemporaryDirectory(prefix="mapmycells-setup-") as temp:
        tmp=Path(temp);archive=a.archive or tmp/"cell_type_mapper-v1.5.5.tar.gz"
        if not archive.is_file():
            if not a.allow_download:raise FileNotFoundError("Supply the original release tarball or pass --allow-download.")
            checked_download(SOURCE,archive,ARCHIVE_SHA)
        if digest(archive)!=ARCHIVE_SHA:raise ValueError("Mismatch in pinned original source SHA-256")
        if not a.verify:install(a,archive,tmp)
        py=a.prefix/"env/bin/python"
        if not py.is_file():raise FileNotFoundError("No qualified interpreter under "+str(a.prefix))
        run=subprocess.run([py,"-B",str(Path(__file__).resolve()),"--inspect",str(archive)],check=True,
                           capture_output=True,text=True)
        record=json.loads(run.stdout)
        if a.expected and record!=json.loads(a.expected.read_bytes()):raise ValueError("Supplied runtime does not match the scientific software inventory.")
        with a.out.open("x") as stream:json.dump(record,stream,indent=2);stream.write("\n")


if __name__=="__main__":
    try:
        if len(sys.argv)==3 and sys.argv[1]=="--inspect":
            print(json.dumps(inspect(Path(sys.argv[2]))))
        else:main()
    except (OSError,ValueError,subprocess.SubprocessError) as e:
        skip=isinstance(e,(PermissionError,FileNotFoundError))
        print(("SKIP3: " if skip else "FAIL2: ")+str(e),file=sys.stderr)
        sys.exit(3 if skip else 2)
