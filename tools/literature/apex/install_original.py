#!/usr/bin/env python3
"""Install a source-identified original APEX runtime for private use on Linux; does not modify the system."""
import argparse
import ctypes.util
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

SOURCE="c8ff6b38b202919c34df41bc94809e96fee857ff"
SOURCE_SHA="8a84136cc13f51723920e1cf4767034dc92158b3c3634cab6b13cd1d2c505356"
OLD="63b605e00766141693a69eee6d630ad8ec3b9de0"
OLD_GZ="4a33245b6d16fe480bae70565618fa3837ecb4d7ca8d15ce8b5e81209f2a300f"
OLD_EXE="ab417f08d69fe0b67fd2b9d2ae5ba22d304aa8a0370f0b36269676b06bc69733"
HEADERS={
    "shrinkwrap":("jonathonl/shrinkwrap","eaac292b255b5de45d6546a794ffbd103335bc40","f6fd4275629effc6eef8aa5c3b1eedcb5c03294d7c70585c4ccecd0ca7b63dbd"),
    "spectra":("yixuan/spectra","334b478a8090ca72a4e62ca6ca303de9f4d0e10c","1c164a07285e147703f6327d3d821ce34eeb36035905dc370fabc6ea88337943"),
    "args":("Taywee/args","ae22269df734a2b0957a9ab4e37be41f61866dbe","d1277e0cf449d1619de10fe99e0c200780089a11da3ab10703ef2affcc51afa8")
}


def download(url, expected):
    with urllib.request.urlopen(url,timeout=120) as response:data=response.read()
    if hashlib.sha256(data).hexdigest()!=expected:raise ValueError("Wrong upstream SHA-256: "+url)
    return data


def unpack(project, commit, digest, directory):
    raw=download(f"https://codeload.github.com/{project}/tar.gz/{commit}",digest)
    with tarfile.open(fileobj=io.BytesIO(raw)) as files:
        for info in files:
            name=Path(info.name)
            if (name.is_absolute() or ".." in name.parts or not (info.isfile() or info.isdir())
                    or name.parts[0]!=project.split("/")[1]+"-"+commit):
                raise ValueError("Unexpected source archive member")
        files.extractall(directory,filter="data")
    return directory/(project.split("/")[1]+"-"+commit)


def build(work, install, jobs):
    # apt only downloads packages; dpkg-deb extracts them inside the temporary build.
    lib=ctypes.util.find_library("hts")
    if not lib or not shutil.which("make") or not shutil.which("g++"):
        raise RuntimeError("Source build requires make, g++, Boost headers and an installed HTSlib runtime. "
                           "The binary-2021 option uses the author's static Linux x86-64 distribution.")
    archive=work/"debs";archive.mkdir();sysroot=work/"sys"
    subprocess.run(["apt-get","download","libhts-dev","libeigen3-dev","r-mathlib"],cwd=archive,check=True)
    packages={}
    for deb in sorted(archive.glob("*.deb")):
        packages[deb.name]=hashlib.sha256(deb.read_bytes()).hexdigest()
        subprocess.run(["dpkg-deb","-x",deb,sysroot],check=True)
    src=unpack("lin-lab/apex",SOURCE,SOURCE_SHA,work)
    headers={name:unpack(project,commit,sha,work) for name,(project,commit,sha) in HEADERS.items()}
    inc=sysroot/"usr/include"
    flags=["-std=c++14","-DMATHLIB_STANDALONE","-include","math.h","-fopenmp","-O1","-pipe","-w",
           "-I"+str(inc/"eigen3"),"-I"+str(inc),"-I"+str(headers["args"]),
           "-I"+str(headers["spectra"]/"include"),"-I"+str(headers["shrinkwrap"]/"include"),"-Isrc/BRENT"]
    libraries=["-fopenmp","-l:"+lib,str(sysroot/"usr/lib/libRmath.a"),"-lz","-lm","-llzma","-lzstd"]
    if any(any(c.isspace() for c in arg) for arg in flags+libraries):
        raise ValueError("Source build needs a destination parent path without whitespace")
    subprocess.run(["make",f"-j{jobs}","CXXFLAGS="+" ".join(flags),"LDFLAGS="+" ".join(libraries)],cwd=src,check=True)
    shutil.copy2(src/"bin/apex",install/"apex")
    sha=hashlib.sha256((install/"apex").read_bytes()).hexdigest()
    (install/"apex.source.properties").write_text(
        f"source_commit={SOURCE}\narchive_sha256={SOURCE_SHA}\nbinary_sha256={sha}\n")
    (install/"build-dependencies.json").write_text(json.dumps(dict(packages=packages,htslib_runtime=lib,
        compiler=subprocess.check_output(["g++","-dumpfullversion"],text=True).strip()),indent=2)+"\n")
    # Preserve the upstream copyright notice and warranty disclaimer with the private build.
    header=(src/"src/Main.cpp").read_text()
    (install/"UPSTREAM-NOTICE.txt").write_text(header[header.index("/*")+2:header.index("*/")].strip()+"\n")


def install(release, destination, jobs):
    destination=destination.resolve()
    if destination.exists():raise FileExistsError("Supply a new installation directory")
    destination.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as name:
        work=Path(name); ready=work/"install";ready.mkdir()
        if release=="source-2023":
            build(work,ready,jobs)
        else:
            raw=download(f"https://raw.githubusercontent.com/lin-lab/apex/{OLD}/bin/apex_Linux_x86_64.gz",OLD_GZ)
            binary=gzip.decompress(raw)
            if hashlib.sha256(binary).hexdigest()!=OLD_EXE:raise ValueError("Original binary SHA-256 mismatch")
            (ready/"apex").write_bytes(binary);(ready/"apex").chmod(0o700)
        probe=subprocess.run([ready/"apex","--help"],capture_output=True)
        if b"APEX: Toolkit for xQTL analysis" not in probe.stdout+probe.stderr:
            raise RuntimeError("Original executable could not start; inspect Linux architecture and required libraries")
        (ready/"apex").chmod(0o700)
        ready.rename(destination)
        print(destination/"apex",hashlib.sha256((destination/"apex").read_bytes()).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--release",choices=["source-2023","binary-2021"],default="source-2023")
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=2)
    a=p.parse_args()
    if not 1<=a.jobs<=64:p.error("--jobs must be between 1 and 64")
    os.umask(0o077)
    install(a.release,a.directory,a.jobs)
