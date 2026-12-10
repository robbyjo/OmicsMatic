#!/usr/bin/env python3
"""Restore optional paper-version R 4.3.2 privately on Ubuntu 24.04 x86-64."""
import argparse
import hashlib
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile
import urllib.request

URL="https://cdn.posit.co/r/ubuntu-2404/pkgs/r-4.3.2_1_amd64.deb"
DIGEST="ddde96383dfd46d9203c70564b6ea41c0279419cdf5a7938428fb58bfcda47d1"


def install(dest,archive):
    dest=dest.resolve()
    if dest.exists() or any(ch.isspace() for ch in str(dest)):
        raise ValueError("Supply a new destination without whitespace (the R shell launcher embeds this path).")
    dest.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as name:
        work=Path(name)
        if archive is None:
            archive=work/"r.deb"
            with urllib.request.urlopen(URL,timeout=90) as src, archive.open("wb") as out:
                shutil.copyfileobj(src,out)
        with archive.open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=DIGEST:
                raise ValueError("R 4.3.2 package checksum mismatch")
        extracted=work/"extracted"
        subprocess.run(["dpkg-deb","-x",archive,extracted],check=True)
        prefix=extracted/"opt/R/4.3.2"
        # Relocate the two shell launchers. The R binaries, libraries and bundled packages remain the supplied files.
        for f in [prefix/"bin/R",prefix/"lib/R/bin/R"]:
            s=f.read_text()
            if "R_HOME_DIR=/opt/R/4.3.2/lib/R" not in s:
                raise ValueError("Unexpected R launcher location")
            f.write_text(s.replace("/opt/R/4.3.2",str(dest/"distribution")))
        ready=work/"ready";ready.mkdir()
        prefix.rename(ready/"distribution")
        bindir=ready/"bin";bindir.mkdir()
        home=dest/"distribution/lib/R"
        for cmd in ["R","Rscript"]:
            f=bindir/cmd
            target=home/"bin/R" if cmd=="R" else dest/"distribution/bin/Rscript"
            f.write_text("#!/bin/sh\nexport RHOME="+shlex.quote(str(home))+"\nexec "+shlex.quote(str(target))+' "$@"\n')
            f.chmod(0o700)
        ready.rename(dest)
    run=subprocess.run([dest/"bin/Rscript","--vanilla","-e",
                        'stopifnot(getRversion()=="4.3.2",requireNamespace("MASS"),requireNamespace("stats4"));'
                        'cat(as.character(getRversion()),as.character(packageVersion("MASS")),"\\n")'])
    if run.returncode:
        raise RuntimeError("The extracted R could not start. Check the compatible Ubuntu runtime libraries.")
    print("Use --r",dest/"bin/R","for the TEMR installer and --rscript",dest/"bin/Rscript","for execution.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--archive",type=Path,help="Optional local copy of the pinned Posit Ubuntu 24.04 package")
    a=p.parse_args()
    os.umask(0o077)
    install(a.directory,a.archive)
