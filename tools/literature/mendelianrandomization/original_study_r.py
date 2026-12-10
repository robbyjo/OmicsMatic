#!/usr/bin/env python3
"""Restore a private Posit build of study-version R for the MendelianRandomization GWAS comparisons."""
import argparse
import hashlib
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import tempfile
import urllib.request

PINS = {"4.2.1":"f12adff4dcfac32f97e427ee7a2f418d08022b432984a95658d9cb94b71f30c1",
        "4.3.2":"ddde96383dfd46d9203c70564b6ea41c0279419cdf5a7938428fb58bfcda47d1"}
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--r",required=True,choices=PINS)
    p.add_argument("--directory",required=True,type=Path)
    p.add_argument("--archive",type=Path,help="Optional original Posit Ubuntu 24.04 amd64 DEB")
    a=p.parse_args()
    dest=a.directory.resolve()
    if platform.system()!="Linux" or platform.machine()!="x86_64":
        p.error("Use an x86-64 Ubuntu 24.04 host or supply an existing compatible Rscript.")
    if dest.exists() or any(c.isspace() for c in str(dest)):
        p.error("Supply a new private directory with a path containing no whitespace.")
    dest.parent.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage=Path(tmp)
        archive=a.archive
        if archive is None:
            archive=stage/"r.deb"
            url="https://cdn.posit.co/r/ubuntu-2404/pkgs/r-"+a.r+"_1_amd64.deb"
            with urllib.request.urlopen(url,timeout=120) as reply, archive.open("wb") as output:
                shutil.copyfileobj(reply,output)
        if sha(archive)!=PINS[a.r]:
            raise ValueError("The supplied interpreter DEB does not match its recorded SHA-256.")
        extracted=stage/"extract"
        subprocess.run(["dpkg-deb","-x",str(archive),str(extracted)],check=True)
        prefix=extracted/"opt"/"R"/a.r
        out=stage/"ready";out.mkdir()
        distribution=dest/"distribution"
        # The Debian shell front ends set R_HOME_DIR to the package installation prefix.
        for launcher in [prefix/"bin/R",prefix/"lib/R/bin/R"]:
            s=launcher.read_text()
            old="/opt/R/"+a.r
            if "R_HOME_DIR="+old+"/lib/R" not in s:raise ValueError("Unrecognized R launcher")
            launcher.write_text(s.replace(old,str(distribution)))
        prefix.rename(out/"distribution")
        wrapper=out/"Rscript"
        wrapper.write_text("#!/bin/sh\nexport RHOME="+shlex.quote(str(distribution/"lib/R"))+
                           "\nexec "+shlex.quote(str(distribution/"bin/Rscript"))+' "$@"\n')
        wrapper.chmod(0o700)
        out.rename(dest)
    subprocess.run([str(dest/"Rscript"),"--vanilla","-e",
                    'stopifnot(as.character(getRversion())==commandArgs(TRUE)[1]);print(R.version.string)',a.r],check=True)
    print("Private interpreter:",dest/"Rscript")

if __name__=="__main__":
    main()
