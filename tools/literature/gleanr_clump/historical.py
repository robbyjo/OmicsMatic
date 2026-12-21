#!/usr/bin/env python3
"""Build the pinned historical source in private scratch and check one prepared fixture on Linux."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile

COMMIT="4dd53255c4cf9037ea6394648c8c4ddc338f6405"
URL="https://codeload.github.com/chrchang/plink-ng/tar.gz/"+COMMIT
ARCHIVE_SHA256="da869584ce2d123ebacd4bae236da28e13d5b957f5a488efc0a1dc8207c1514a"


def run(archive,fixture):
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=ARCHIVE_SHA256:
        raise ValueError("Restore the pinned source archive from "+URL)
    with tempfile.TemporaryDirectory(prefix="plink-1.90b6.4-") as t:
        root=Path(t)
        source=root/"1.9"
        source.mkdir()
        # Legacy source uses a relative path for the system zlib header.
        z=root/"zlib-1.2.11"
        z.mkdir()
        (z/"zlib.h").symlink_to("/usr/include/zlib.h")
        prefix="plink-ng-"+COMMIT+"/1.9/"
        with tarfile.open(archive) as tar:
            for m in tar:
                if m.isfile() and m.name.startswith(prefix):
                    name=m.name[len(prefix):]
                    if re.fullmatch(r"[\w.-]+",name):
                        (source/name).write_bytes(tar.extractfile(m).read())
        env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",TMPDIR=t)
        def invoke(*args):
            x=subprocess.run(args,cwd=source,env=env,capture_output=True,text=True,timeout=360)
            if x.returncode:
                raise RuntimeError(x.stderr[:1100]+x.stdout[-400:])
            return x.stdout
        build=["make","-j1","plink64","CFLAGS=-O1 -std=gnu++11","ARCH64=",
               "BLASFLAGS64=-llapack -lblas","ZLIB64=-lz"]
        invoke(*build)
        version=invoke("./plink","--version").strip().splitlines()[0]
        if not version.startswith("PLINK v1.90b6.4 "):
            raise ValueError(version)
        invoke("./plink","--bfile",str(fixture/"panel"),"--clump",str(fixture/"scores.txt"),
               "--clump-p1","1","--clump-p2","1","--clump-r2","0.2","--clump-kb","250",
               "--threads","1","--memory","96","--out","test")
        raw=(source/"test.clumped").read_text()
        return dict(version=version,compiler=invoke("g++","--version").splitlines()[0],build=build,
                    commit=COMMIT,sha256=ARCHIVE_SHA256,report=raw,
                    leads=[l.split()[2] for l in raw.splitlines()[1:] if l.strip()])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    ap.add_argument("fixture",type=Path)
    options=ap.parse_args()
    print(json.dumps(run(options.archive.resolve(),options.fixture.resolve())))
