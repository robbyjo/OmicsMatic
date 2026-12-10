#!/usr/bin/env python3
"""Install the pinned original TEMR R package privately. No administrator access is used."""
import argparse
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request

SOURCES = {
    "TEMR": ("6566f33527c6e575aaced2840518c1a11aaa2957",
             "62d3dd0154bfadc6ef4401ff08204d9c2db021aedb4adcdda603f949562fdea1"),
    "TEMR_Simul": ("b4cccda71ff1d2848184473cfdb2394e8d1dcbf9",
                   "cc5c95073659eee48ae85b7cea43b6bb0872c296c1dc29f30e6659fe77a8f8aa"),
}
IDENTITY_FILES = ["DESCRIPTION", "NAMESPACE", "R/TEMR", "R/TEMR.rdb", "R/TEMR.rdx", "Meta/package.rds",
                  "Meta/nsInfo.rds"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def acquire(project, parent):
    commit, digest = SOURCES[project]
    url = f"https://codeload.github.com/hhoulei/{project}/tar.gz/{commit}"
    with urllib.request.urlopen(url, timeout=60) as response:
        raw = response.read()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise RuntimeError(f"Wrong SHA-256 for {project} at {commit}")
    root = f"{project}-{commit}"
    with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
        for member in archive:
            p = Path(member.name)
            if (p.is_absolute() or ".." in p.parts or p.parts[0] != root
                    or not (member.isdir() or member.isfile())):
                raise ValueError("Unexpected upstream archive member")
        archive.extractall(parent, filter="data")
    return parent/root


def install(destination, r):
    destination=destination.resolve()
    if destination.exists():
        raise FileExistsError("Supply a new private --library directory.")
    if not shutil.which(r):
        raise RuntimeError("Install R and its recommended MASS package, then rerun the installer.")
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        work=Path(temp)
        source=acquire("TEMR",work)
        lib=work/"library"
        lib.mkdir()
        subprocess.run([r,"--vanilla","--slave","-e",
                        "stopifnot(requireNamespace('MASS',quietly=TRUE), requireNamespace('stats4',quietly=TRUE))"],
                       check=True)
        subprocess.run([r,"CMD","INSTALL","--library="+str(lib),str(source)],check=True)
        pkg=lib/"TEMR"
        commit,digest=SOURCES["TEMR"]
        lines=["version=0.1.0","source_commit="+commit,"archive_sha256="+digest]
        for f in IDENTITY_FILES:
            lines.append(f+"="+sha(pkg/f))
        (lib/"TEMR-source.properties").write_text("\n".join(lines)+"\n",encoding="ascii")
        lib.rename(destination)
    print("Set TEMR_R_LIBRARY to",destination)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library",type=Path,required=True)
    p.add_argument("--r",default="R",help="R executable with MASS and stats4")
    a=p.parse_args()
    os.umask(0o077)
    install(a.library,a.r)
