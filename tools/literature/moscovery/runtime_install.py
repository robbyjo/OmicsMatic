#!/usr/bin/env python3
"""Restore the Zenodo MosCoverY v1 R scripts and the qualified pinned dplyr runtime."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile

LOCK = "fd0ec5f60ca9066f7fc839d76810c2f14ccf6f37798709135bdf7d409323dbf5"
ORDER = "cli generics glue magrittr pkgconfig R6 rlang utf8 withr lifecycle vctrs pillar tidyselect tibble dplyr".split()


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def verify(p, row):
    if p.stat().st_size != row["bytes"] or sha(p) != row["sha256"]:
        raise ValueError("Unexpected source size or checksum for " + str(p))


def download(url, path):
    with urllib.request.urlopen(url, timeout=180) as r, path.open("xb") as f:
        shutil.copyfileobj(r, f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix", type=Path, required=True)
    p.add_argument("--source-zip", type=Path)
    p.add_argument("--dependency-bundle", type=Path)
    p.add_argument("--download", action="store_true", help="fetch missing sources from the cited public archives")
    p.add_argument("--all-dependencies", action="store_true", help="compile all 15 packages into the private library")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--references", type=Path)
    a = p.parse_args()
    refs = a.references or next((r for d in Path(__file__).resolve().parents
                                 if (r:=d/"docs/literature/moscovery/ORIGINAL-REFERENCES.json").is_file()),None)
    if not refs or not refs.is_file() or sha(refs)!=LOCK:
        p.error("Set --references to the published ORIGINAL-REFERENCES.json")
    if not a.download and not (a.source_zip and a.dependency_bundle):
        p.error("Supply both local archives or allow --download")
    doc = json.loads(refs.read_text())
    objects = {i["file"]:i for i in doc["gcs"]}
    deps = {i["name"]:i for i in doc["dependencies"]}
    if set(deps)!=set(ORDER):
        raise ValueError("Incomplete dependency lock")
    r_home = subprocess.check_output([a.rscript,"--vanilla","-e","cat(R.home())"],text=True).strip()
    prefix = a.prefix.resolve()
    prefix.mkdir(parents=True, exist_ok=False)
    try:
        with tempfile.TemporaryDirectory(dir=prefix) as tmp:
            tmp = Path(tmp)
            source = a.source_zip or tmp/"MosCoverY-v1.zip"
            if not a.source_zip:
                download(objects["MosCoverY-v1.zip"]["source"],source)
            verify(source,objects["MosCoverY-v1.zip"])
            root=prefix/"source"
            with zipfile.ZipFile(source) as z:
                for n in z.namelist():
                    if n.endswith("/"):
                        continue
                    name = n.split("/",1)[1]
                    if name not in doc["source_archive"] or ".." in Path(name).parts:
                        raise ValueError("Unexpected archived source path")
                    if name.startswith(("scripts/","resources/")) or name in ("README.md","LICENSE"):
                        data=z.read(n)
                        if hashlib.sha256(data).hexdigest()!=doc["source_archive"][name]:
                            raise ValueError("Checksum mismatch: "+name)
                        dest=root/name
                        dest.parent.mkdir(parents=True,exist_ok=True)
                        dest.write_bytes(data)
            if a.dependency_bundle:
                verify(a.dependency_bundle,objects["r-dependencies-v1.zip"])
            lib=prefix/"lib"
            lib.mkdir()
            env=dict(os.environ,R_LIBS_USER=str(lib),TMPDIR=str(tmp))
            states={}
            resolve='args<-commandArgs(TRUE);for(p in args) {v<-tryCatch(as.character(packageVersion(p)),error=function(e) "MISSING");cat(p,v,"\\n")}'
            current=dict(line.split() for line in subprocess.check_output(
                [a.rscript,"--vanilla","-e",resolve,*ORDER],text=True,env=env).splitlines())
            for pkg in ORDER:
                row=deps[pkg]
                if pkg!="dplyr" and not a.all_dependencies and current.get(pkg)==row["version"]:
                    states[pkg]="existing exact version"
                    continue
                path=tmp/row["file"]
                if a.dependency_bundle:
                    with zipfile.ZipFile(a.dependency_bundle) as z:
                        path.write_bytes(z.read(row["file"]))
                else:
                    download(row["url"],path)
                verify(path,row)
                subprocess.run([str(Path(r_home)/"bin/R"),"CMD","INSTALL","--no-multiarch","-l",lib,path],
                               check=True,env=env)
                states[pkg]="private source install"
            actual=subprocess.check_output([a.rscript,"--vanilla","-e",
                'library(dplyr);cat(as.character(packageVersion("dplyr")),as.character(getRversion()),find.package("dplyr"),sep="\\n")'],
                env=env,text=True).strip().splitlines()
            if actual[0]!=deps["dplyr"]["version"] or Path(actual[2]).resolve()!=(lib/"dplyr").resolve():
                raise ValueError("Fresh R did not load the pinned private dplyr")
            receipt=dict(status="PASS",release="v1",commit=doc["source_commit"],R=actual[1],dplyr=actual[0],
                         packages=states,private_namespace=True)
            (prefix/"install.json").write_text(json.dumps(receipt,indent=2)+"\n")
        print(f"Use --source-dir {root} --r-library {lib} --rscript {a.rscript}")
    except BaseException:
        shutil.rmtree(prefix)
        raise


if __name__=="__main__":
    main()
