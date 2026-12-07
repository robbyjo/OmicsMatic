"""Restore the exact P153 software archive and probe the analysis-table Snakemake installation."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import tarfile
import zipfile
import requests

COMMIT="b04a2a1aaf4c5a2a811347289981e217579d239b"
SOURCE="https://zenodo.org/api/records/18320671/files/EngreitzLab/eQTLEnrichment-v1.0.zip/content"
CSV="https://api.anaconda.org/download/bioconda/csvtk/0.22.0/linux-64/csvtk-0.22.0-h9ee0642_1.tar.bz2"
EXPECTED={"eQTLEnrichment-v1.0.zip":"9e146ce58639018e2b7a4505391c5fcff773c46e3a339c712313f07979bd827e",
          "csvtk-0.22.0-h9ee0642_1.tar.bz2":"45eb87fee1a2cd859f6866d3c8018838c5326a6fadba51a8801bbe9b72f2f8b8"}
CSV_BINARY="4e34056aa174914277dbf6c2f78ac0ba4fb6e9d73eb18ed952d286456204ed3c"
DEFAULT=Path.home()/".local/opt/omicsmatic/eqtl-enrichment/1.0"

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def fetch(directory,name,url):
    f=directory/name
    if not f.exists():
        response=requests.get(url,timeout=120);response.raise_for_status()
        if hashlib.sha256(response.content).hexdigest()!=EXPECTED[name]:raise ValueError("Bad upstream checksum")
        f.write_bytes(response.content)
    if sha(f)!=EXPECTED[name]:raise ValueError("Source checksum mismatch: "+name)
    return f

def check_or_write(path,data):
    if path.exists():
        if path.read_bytes()!=data:raise ValueError("Existing installation differs: "+path.name)
    else:
        path.parent.mkdir(exist_ok=True,parents=True);path.write_bytes(data)

def install(prefix,cache,python):
    cache.mkdir(exist_ok=True,parents=True)
    zpath=fetch(cache,"eQTLEnrichment-v1.0.zip",SOURCE)
    cpath=fetch(cache,"csvtk-0.22.0-h9ee0642_1.tar.bz2",CSV)
    with zipfile.ZipFile(zpath) as z:
        for e in z.infolist():
            name=PurePosixPath(e.filename)
            if name.is_absolute() or ".." in name.parts:raise ValueError("Invalid archive path")
            if not e.is_dir() and len(name.parts)>1:check_or_write(prefix/"source"/Path(*name.parts[1:]),z.read(e))
    binary=prefix/"bin/csvtk"
    with tarfile.open(cpath) as t:check_or_write(binary,t.extractfile("bin/csvtk").read())
    if sha(binary)!=CSV_BINARY:raise ValueError("Unexpected csvtk executable")
    binary.chmod(0o755)
    venv=prefix/"python";vpython=venv/"bin/python"
    if not vpython.exists():
        subprocess.run([str(python),"-m","venv","--system-site-packages",str(venv)],check=True)
    try:
        versions=subprocess.check_output([str(vpython),"-c","import snakemake,numpy,pandas;print(snakemake.__version__,numpy.__version__,pandas.__version__)"],text=True,stderr=subprocess.DEVNULL).strip()
    except subprocess.CalledProcessError:versions=""
    if versions!="7.32.4 1.23.5 1.5.3":
        subprocess.run([str(vpython),"-m","pip","install","--no-cache-dir","snakemake==7.32.4","pulp==2.7.0","numpy==1.23.5","pandas==1.5.3"],check=True)
    wrapper=prefix/"bin/snakemake"
    check_or_write(wrapper,b'#!/bin/sh\nexec "$(dirname "$0")/../python/bin/python" -m snakemake "$@"\n');wrapper.chmod(0o755)
    return zpath,cpath

def probe(prefix,zipfile_,csvfile):
    get=lambda *cmd:subprocess.check_output(cmd,text=True).strip()
    rcode="""p<-c('data.table','dplyr','forcats','ggplot2','optparse','plyr','readr','stringr','tidyr','R.utils','jsonlite'); cat(jsonlite::toJSON(list(R=R.version.string,packages=setNames(lapply(p,function(k)as.character(packageVersion(k))),p)),auto_unbox=TRUE))"""
    pycode="import sys,numpy,pandas,snakemake,json;print(json.dumps(dict(python=sys.version.split()[0],numpy=numpy.__version__,pandas=pandas.__version__,snakemake=snakemake.__version__)))"
    src=prefix/"source";deployed={}
    with zipfile.ZipFile(zipfile_) as z:
        for entry in z.infolist():
            n=PurePosixPath(entry.filename)
            if entry.is_dir() or len(n.parts)<2:continue
            rel=Path(*n.parts[1:]);expected=hashlib.sha256(z.read(entry)).hexdigest()
            if sha(src/rel)!=expected:raise ValueError("Original source file changed")
            deployed[rel.as_posix()]=expected
    git_archive_url="https://codeload.github.com/EngreitzLab/eQTLEnrichment/tar.gz/"+COMMIT
    repo=requests.get(git_archive_url,timeout=120);repo.raise_for_status()
    with tarfile.open(fileobj=io.BytesIO(repo.content),mode="r:gz") as git:
        git_files={"/".join(PurePosixPath(member.name).parts[1:]):hashlib.sha256(git.extractfile(member).read()).hexdigest()
                   for member in git.getmembers() if member.isfile()}
    if git_files!=deployed:raise ValueError("Referenced Git commit differs from Zenodo distribution")
    snakemake=get(str(prefix/"bin/snakemake"),"--version")
    if snakemake!="7.32.4":raise ValueError("Unexpected workflow engine")
    return dict(status="PASS",upstream_commit=COMMIT,tag="v1.0",branch_at_qualification="integrated",license="MIT",github_archive=git_archive_url,github_zip_matching_files=len(git_files),
                archive=dict(url=SOURCE,sha256=sha(zipfile_),zenodo_md5="d64f2b2707a7cc60c95226adce14ce9c",bytes=zipfile_.stat().st_size),
                source_dir="$EQTL_ENRICHMENT_HOME/source",executables="$EQTL_ENRICHMENT_HOME/bin",source_files=deployed,
                snakemake=snakemake,python=json.loads(get(str(prefix/"python/bin/python"),"-c",pycode)),
                R=json.loads(get("Rscript","--vanilla","-e",rcode)),csvtk=dict(version=get(str(prefix/"bin/csvtk"),"version"),distribution=CSV,
                    archive_sha256=sha(csvfile),binary_sha256=sha(prefix/"bin/csvtk")),bedtools=get("bedtools","--version"))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--prefix",type=Path,default=DEFAULT)
    p.add_argument("--cache",type=Path,required=True);p.add_argument("--python",type=Path,required=True,help="Python 3.10 with venv and pip")
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    z,c=install(a.prefix,a.cache,a.python);a.out.write_text(json.dumps(probe(a.prefix,z,c),indent=2)+"\n")
