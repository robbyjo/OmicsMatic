"""Install the archived GPL wrapper and EWCE around a private unmodified official MAGMA 1.10."""
import argparse
import json
import os
import shutil
from pathlib import Path
import subprocess
import tempfile
import urllib.request
import zipfile

from original_references import ARCHIVES, sha

REVISION = "dbaa4ff9e17853a1a82131666e5a1549b28a9baf"
BINARY_URL = f"https://raw.githubusercontent.com/cadeleeuw/MAGMA/{REVISION}/program/magma_v1.10_static.zip"
BINARY_ARCHIVE = "d8b20778b773f47b4fb0f1020baefebc92b11ee65946e708a618d494d6819e39"
BINARY = "77fa456229963c9fb99e9f55bff61b68302f2f989d588ffd11cdd101fc6edab4"
PACKAGE = "MAGMA_Celltyping-4e6725fe1a13a2f92836401139d9b013bc0a09f6.tar.gz"
EWCE = "EWCE_1.16.0.tar.gz"


def fetch(urls, target, expected):
    for url in urls:
        try:
            urllib.request.urlretrieve(url, target)
        except OSError:
            continue
        if sha(target) != expected:
            raise ValueError("Upstream checksum differs: "+target.name)
        return
    raise RuntimeError("Could not retrieve "+target.name+" from its original provider")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True,help="restored generation-pinned public reference directory")
    p.add_argument("--runtime",type=Path,required=True,help="fresh private Linux x86-64 runtime directory")
    p.add_argument("--dependencies",type=Path,required=True,help="published ORIGINAL-DEPENDENCIES.json")
    p.add_argument("--dependency-cache",type=Path,help="optional local copies of the exact pinned public dependency sources")
    p.add_argument("--private-magma-zip",type=Path,help="private official archive; otherwise retrieve from its author")
    args = p.parse_args()
    final, inputs = args.runtime.absolute(), args.inputs.resolve(strict=True)
    if final.exists() or final.is_symlink(): raise FileExistsError("Use a fresh private runtime path")
    for name in (PACKAGE,EWCE):
        if sha(inputs/name)!=ARCHIVES[name][0]: raise ValueError("Unverified source: "+name)
    final.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=final.parent) as td:
        work = Path(td)
        stage = work/"runtime"
        lib, bindir = stage/"Rlib", stage/"bin"
        lib.mkdir(parents=True)
        bindir.mkdir()
        binary = args.private_magma_zip
        if not binary:
            binary = work/"magma_v1.10_static.zip"
            fetch([BINARY_URL],binary,BINARY_ARCHIVE)
        if sha(binary)!=BINARY_ARCHIVE: raise ValueError("Incorrect private MAGMA 1.10 static archive")
        with zipfile.ZipFile(binary) as z:
            if set(z.namelist())!={"magma","README","CHANGELOG","manual_v1.10.pdf"}:
                raise ValueError("Unexpected MAGMA archive members")
            z.extractall(bindir)
        (bindir/"magma").chmod(0o700)
        if sha(bindir/"magma")!=BINARY: raise ValueError("Incorrect extracted MAGMA binary")
        subprocess.run([str(bindir/"magma"),"--version"],check=True)
        dest = work/"packages/src/contrib"
        dest.mkdir(parents=True)
        private = []
        for row in json.loads(args.dependencies.read_bytes()):
            name = row["file"].split("_",1)[0]
            if name=="EWCE": continue
            f = dest/row["file"]
            mirrors = [row["source"]]
            if "cloud.r-project.org" in row["source"]:
                mirrors.append(f"https://cran.r-project.org/src/contrib/Archive/{name}/{f.name}")
            cached = args.dependency_cache/f.name if args.dependency_cache else None
            if cached and cached.is_file():
                if sha(cached)!=row["sha256"]: raise ValueError("Incorrect dependency cache: "+f.name)
                shutil.copyfile(cached, f)
            else:
                fetch(mirrors,f,row["sha256"])
            private.append(name)
        env = dict(os.environ,R_LIBS_USER=str(lib))
        expr = """
a <- commandArgs(TRUE)
tools::write_PACKAGES(a[1], type="source")
repo <- paste0("file://",normalizePath(file.path(a[1],"..","..")))
install.packages(a[-1],lib=Sys.getenv("R_LIBS_USER"),repos=repo,type="source",Ncpus=4)
stopifnot(all(vapply(a[-1],requireNamespace,logical(1),quietly=TRUE)))
"""
        subprocess.run(["Rscript","--vanilla","-e",expr,str(dest),*private],env=env,check=True)
        for source in [inputs/EWCE,inputs/PACKAGE]:
            subprocess.run(["R","CMD","INSTALL","-l",str(lib),str(source)],env=env,check=True)
        verify = 'stopifnot(packageVersion("EWCE")=="1.16.0",packageVersion("MAGMA.Celltyping")=="2.0.15")'
        subprocess.run(["Rscript","--vanilla","-e",verify],env=env,check=True)
        stage.rename(final)
    print(final)


if __name__=="__main__":
    main()
