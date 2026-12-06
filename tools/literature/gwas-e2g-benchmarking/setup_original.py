#!/usr/bin/env python3
"""Set up or inspect the private runtime for the four qualified P153 statistical rules."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
from urllib.request import urlopen

COMMIT = "c43bee694c6abfa1cf54477fc433ba8e370ded18"
SOURCE_SHA = "0058e3627dee74ac0485ba218a0765e4a12550c3b228dccd614c77dc4ede0366"
CSVTK_SHA = "e5c468fecac0722c17fe943ddd4c8703b2fd1d9f84599a01d6bd6ef7236d0495"
CSVTK_URL = "https://conda.anaconda.org/bioconda/linux-64/csvtk-0.31.0-h9ee0642_0.tar.bz2"
PYTHON_PACKAGES = {"snakemake":"7.32.4", "PuLP":"2.7.0", "polars":"1.31.0", "pandas":"2.2.3"}
R_PACKAGES = ("dplyr","tidyr","stringr","data.table","optparse","plyr","R.utils")


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def cmd(argv):
    return subprocess.check_output(argv, text=True, stderr=subprocess.STDOUT).strip()


def restore(args):
    if not args.allow_install:
        raise PermissionError("To install an isolated workflow runtime, pass --allow-install and --allow-download.")
    if args.prefix.exists():
        raise ValueError("Use an unused private prefix to preserve existing runtimes.")
    if not args.allow_download:
        raise PermissionError("Setup needs Python packages and checksum-pinned csvtk. Pass --allow-download or select an existing installation with --verify.")
    args.prefix.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=args.prefix) as temp:
        folder=Path(temp)
        with tarfile.open(args.archive) as tar:
            parent="GWAS_E2G_benchmarking-"+COMMIT+"/"
            chosen=[i for i in tar.getmembers() if i.name.startswith(parent) and
                    i.name[len(parent):].split("/")[0] in ("workflow","config","LICENSE.txt","README.md")]
            tar.extractall(folder, members=chosen, filter="data")
        (folder/parent).rename(args.prefix/"source")
        with urlopen(CSVTK_URL,timeout=150) as src,(folder/"csvtk.tar.bz2").open("xb") as dest:
            shutil.copyfileobj(src,dest)
        if sha(folder/"csvtk.tar.bz2")!=CSVTK_SHA:
            raise ValueError("csvtk package SHA-256 mismatch")
        (args.prefix/"bin").mkdir()
        with tarfile.open(folder/"csvtk.tar.bz2") as tar:
            with tar.extractfile("bin/csvtk") as src,(args.prefix/"bin/csvtk").open("xb") as dest:
                shutil.copyfileobj(src,dest)
        (args.prefix/"bin/csvtk").chmod(0o755)
    subprocess.run([str(args.python),"-m","venv","--system-site-packages",str(args.prefix/"engine")],check=True)
    py=args.prefix/"engine/bin/python"
    subprocess.run([py,"-m","pip","install","--no-cache-dir",*[k+"=="+v for k,v in PYTHON_PACKAGES.items()]],check=True)


def verify(args):
    root = args.prefix/"source"
    files = {}
    with tarfile.open(args.archive) as tar:
        parent="GWAS_E2G_benchmarking-"+COMMIT+"/"
        for member in tar.getmembers():
            if not member.isfile() or not member.name.startswith(parent): continue
            rel=member.name[len(parent):]
            if rel.split("/")[0] not in ("workflow","config","LICENSE.txt","README.md"): continue
            with tar.extractfile(member) as f: expected=hashlib.file_digest(f,"sha256").hexdigest()
            if sha(root/rel)!=expected: raise ValueError("Original file changed: "+rel)
            files[rel]=expected
    if set(files)!={p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}:
        raise ValueError("Original workflow source has missing or extra files")
    py=args.prefix/"engine/bin/python"
    packages=json.loads(cmd([py,"-c","import json,sys,importlib.metadata as m;print(json.dumps(dict(python=sys.version.split()[0],packages={p:m.version(p) for p in sys.argv[1:]})))",*PYTHON_PACKAGES]))
    if packages["packages"]!=PYTHON_PACKAGES: raise ValueError("Unexpected workflow engine or Python package versions")
    rscript=shutil.which("Rscript")
    bedtools=shutil.which("bedtools")
    if not rscript or not bedtools: raise FileNotFoundError("Provide Rscript, its listed packages, and bedtools 2.31.1 on PATH.")
    r=cmd([rscript,"--vanilla","-e",'for(p in commandArgs(TRUE)) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\\n")',*R_PACKAGES])
    if "MISSING" in r:
        missing=[line.split()[0] for line in r.splitlines() if line.endswith("MISSING")]
        raise FileNotFoundError("Install the missing R packages and retry: "+", ".join(missing))
    csvtk=args.prefix/"bin/csvtk"
    versions={"R":cmd([rscript,"--version"]),"R_packages":dict(line.split() for line in r.splitlines()),
              "bedtools":cmd([bedtools,"--version"]),"csvtk":cmd([csvtk,"version"]),
              "csvtk_binary_sha256":sha(csvtk),**packages}
    if versions["csvtk_binary_sha256"]!="0556bd7e41de2483be92db31f8a3e86d669f45e2e7a3151f8518610fa98655db":
        raise ValueError("Unqualified csvtk binary")
    if versions["bedtools"]!="bedtools v2.31.1" or versions["csvtk"]!="csvtk v0.31.0":
        raise ValueError("Supply the qualified bedtools 2.31.1 and csvtk 0.31.0.")
    return {"status":"PASS","release":"1.0","commit":COMMIT,"source_archive_sha256":SOURCE_SHA,
            "license":"MIT","source_files":files,"csvtk_package_sha256":CSVTK_SHA,
            "software":versions,"scope":"Qualified native shell and R dependencies for both selected Snakemake target graphs."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",required=True,type=Path)
    p.add_argument("--prefix",required=True,type=lambda x:Path(x).absolute())
    p.add_argument("--python",default=sys.executable,type=Path,help="Python 3.9-3.11 for Snakemake")
    p.add_argument("--allow-install",action="store_true")
    p.add_argument("--allow-download",action="store_true")
    p.add_argument("--verify",action="store_true")
    p.add_argument("--expected",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    try:
        if platform.system()!="Linux" or platform.machine()!="x86_64":
            raise FileNotFoundError("Use an authorized Linux x86_64 host for the original Snakemake benchmark.")
        if sha(a.archive)!=SOURCE_SHA: raise ValueError("Unexpected original release archive SHA-256")
        if not a.verify: restore(a)
        data=verify(a)
        if a.expected and data!=json.loads(a.expected.read_bytes()):
            raise ValueError("Runtime differs from the published scientific comparison. Supply matching R and Python package versions.")
        with a.out.open("x") as out:json.dump(data,out,indent=2);out.write("\n")
    except (OSError,ValueError,subprocess.SubprocessError) as err:
        skip=isinstance(err,(FileNotFoundError,PermissionError))
        print(("SKIP3: " if skip else "FAIL2: ")+str(err),file=sys.stderr)
        sys.exit(3 if skip else 2)


if __name__=="__main__":
    main()
