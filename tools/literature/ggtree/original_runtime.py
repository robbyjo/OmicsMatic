"""Freeze a qualified Linux ggtree installation or restore its exact conda-forge packages."""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def snapshot(prefix, lock):
    rows = []
    for p in sorted((prefix / "conda-meta").glob("*.json")):
        pkg = json.loads(p.read_text())
        rows.append([pkg[k] for k in ("name", "version", "build", "url", "sha256", "md5")])
    if not any(r[:2] == ["r-base", "4.1.3"] for r in rows):
        raise ValueError("The prefix must contain original ggtree 3.2.1")
    with lock.open("x", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(["name","version","build","url","sha256","md5"])
        out.writerows(rows)


def restore(prefix, lock, cache, micromamba, source):
    if digest(source) != "6803a1dd37c6fd86fa1ec7ec6a62c8423676b5f045c45da1b47f127fdb4b6362":
        raise ValueError("Original Bioconductor ggtree 3.2.1 source mismatch")
    if prefix.exists():
        raise FileExistsError("Choose a new runtime prefix")
    cache.mkdir(parents=True, exist_ok=True)
    with lock.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    def stage(r):
        if not r["url"].startswith(("https://conda.anaconda.org/conda-forge/", "https://conda.anaconda.org/bioconda/")):
            raise ValueError("The restore lock contains an unknown repository URL")
        path = cache / r["url"].removeprefix("https://conda.anaconda.org/")
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.is_file():
            temp = path.with_suffix(path.suffix + ".partial")
            with urllib.request.urlopen(r["url"], timeout=120) as inp, temp.open("xb") as out:
                while chunk := inp.read(1 << 20):
                    out.write(chunk)
            if digest(temp) != r["sha256"]:
                raise ValueError(f"Public package checksum differs: {path.name}")
            temp.rename(path)
        if digest(path) != r["sha256"]:
            raise ValueError(f"Cached package checksum differs: {path.name}")
        return path.as_uri()+"#"+r["md5"]
    with ThreadPoolExecutor(6) as pool:
        packages = list(pool.map(stage,rows))
    explicit = cache / "ggtree-explicit.txt"
    explicit.write_text("@EXPLICIT\n"+"\n".join(packages)+"\n")
    env = dict(os.environ, MAMBA_ROOT_PREFIX=str(cache/"solver"))
    subprocess.run([micromamba,"create","--no-rc","--offline","-y","-p",prefix,"-f",explicit],env=env,check=True)
    installed = {p["name"]:(p["version"],p["build"],p["md5"]) for p in
                 (json.loads(f.read_text()) for f in (prefix/"conda-meta").glob("*.json"))}
    if installed != {r["name"]:(r["version"],r["build"],r["md5"]) for r in rows}:
        raise ValueError("Restored package inventory differs from the qualified prefix")
    subprocess.run([prefix/"bin/R","CMD","INSTALL","--no-multiarch",source],check=True)
    check(prefix)

def audit(prefix, restored, lock, source, out):
    if digest(source)!="6803a1dd37c6fd86fa1ec7ec6a62c8423676b5f045c45da1b47f127fdb4b6362":
        raise ValueError("Wrong source archive")
    with lock.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    expected={r["name"]:(r["version"],r["build"],r["md5"]) for r in rows}
    observed=[]
    for env in (prefix,restored):
        pkgs=[json.loads(x.read_text()) for x in (env/"conda-meta").glob("*.json")]
        if {p["name"]:(p["version"],p["build"],p["md5"]) for p in pkgs}!=expected:
            raise ValueError("Installed dependency inventory differs from source lock")
        check(env)
        probe='''
        cat(jsonlite::toJSON(list(R=as.character(getRversion()),
            packages=as.list(vapply(c("ape","dplyr","ggplot2","ggtree","treeio","tidytree","svglite","jsonlite"),
               function(k) as.character(packageVersion(k)),character(1)))),auto_unbox=TRUE))
        '''
        observed.append(json.loads(subprocess.check_output([env/"bin/Rscript","--vanilla","-e",probe])))
    if observed[0]!=observed[1]:
        raise ValueError("Original package version probe differs after restore")
    out.write_text(json.dumps({"status":"PASS","source_sha256":digest(source),
        "source_commit":"d3747e636fe1a6a9e09b56a3a3899208ebd05547","source_license":"Artistic-2.0",
        "bioconductor_release":"3.14","observed":observed[0],"qualified_packages":len(rows),
        "lock":lock.name,"lock_sha256":digest(lock),"independent_offline_install_versions_match":True,
        "independent_offline_install_layout_smoke_passed":True},indent=2)+"\n")

def check(prefix):
    code = """
    suppressPackageStartupMessages(library(ggtree))
    stopifnot(getRversion()=="4.1.3",packageVersion("ggtree")=="3.2.1",
              packageVersion("ggplot2")=="3.3.5",packageVersion("treeio")=="1.18.0")
    tree<-ape::read.tree(text="(A:1,(B:2,C:3):4);")
    p<-ggtree(tree)
    stopifnot(nrow(p$data)==5L,max(p$data$x)==7)
    """
    subprocess.run([prefix/"bin/Rscript","--vanilla","-e",code],check=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    for command,fields in (("snapshot",("prefix","lock")),("restore",("prefix","lock","cache","micromamba","source")),("check",("prefix",)),("audit",("prefix","restored","lock","source","out"))):
        group=sub.add_parser(command)
        for field in fields:group.add_argument("--"+field,required=True,type=lambda s:Path(s).resolve())
    a=vars(parser.parse_args())
    {"snapshot":snapshot,"restore":restore,"check":check,"audit":audit}[a.pop("command")](**a)
