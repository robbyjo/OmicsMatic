#!/usr/bin/env python3
"""Install the exact archived GenABEL comparator in a new private R library."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request

ARCHIVES = [
    ("GenABEL.data","1.0.0","2c28d5df63ae13545cf7aea6ce5f22ae1bbb58219fdaed6c1d5d5affc072c65c"),
    ("GenABEL","1.8-0","434fc806b918738ec67171a37a47099d1706332819317e368fe0ccb8f149a469"),
]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r",type=Path,required=True,help="R executable with MASS and its C/C++ build toolchain")
    parser.add_argument("--library",type=Path,required=True,help="New private directory")
    parser.add_argument("--system-compiler",action="store_true",help="Use gcc/g++/gfortran with the selected Linux R")
    args=parser.parse_args()
    lib=args.library.expanduser().resolve()
    r=args.r.resolve(strict=True)
    if lib.exists():parser.error("Supply a new --library directory")
    lib.mkdir(parents=True)
    env=dict(os.environ,R_LIBS_USER=str(lib),PATH=str(r.parent)+os.pathsep+os.environ.get("PATH",""))
    with tempfile.TemporaryDirectory(prefix="genabel-build-") as td:
        stage=Path(td)
        if args.system_compiler:
            make=stage/"Makevars";make.write_text("CC=gcc\nCXX=g++\nCXX11=g++\nFC=gfortran\nF77=gfortran\nSHLIB_CXXLD=g++\nSHLIB_LD=gcc\n")
            env["R_MAKEVARS_USER"]=str(make)
        for package,version,expected in ARCHIVES:
            archive=stage/f"{package}_{version}.tar.gz"
            url=f"https://cran.r-project.org/src/contrib/Archive/{package}/{archive.name}"
            with urllib.request.urlopen(url,timeout=120) as response,archive.open("wb") as out:
                shutil.copyfileobj(response,out)
            if hashlib.sha256(archive.read_bytes()).hexdigest()!=expected:raise ValueError("Archive checksum mismatch: "+url)
            subprocess.run([str(r),"CMD","INSTALL","--preclean","--library="+str(lib),str(archive)],env=env,cwd=stage,check=True)
    subprocess.run([str(r),"--vanilla","--slave","-e",
                    "library(GenABEL);stopifnot(packageDescription('GenABEL')[['Version']]=='1.8-0',packageDescription('GenABEL.data')[['Version']]=='1.0.0')"],env=env,check=True)

if __name__=="__main__":
    main()
