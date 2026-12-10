#!/usr/bin/env python3
"""Install an original CRAN MendelianRandomization release into a new private R library."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

PINS = {
    "0.7.0":"cad7cc1b6964fc7d299864378694c5fd947caa83796a1958e581299796b854c7",
    "0.9.0":"368c20e55dffbe5712790cf9d91bcaeb59d13fe67835af4fc51bd24928ae7780",
    "0.10.0":"0851e91f826424f20fd4a58348ffe161d147bdc091d24d676e14d4cd6180e13c",
}
INSTALL = r"""
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
repo <- a[4]
work <- tempfile();dir.create(work)
utils::untar(a[2],files="MendelianRandomization/DESCRIPTION",exdir=work)
desc <- read.dcf(file.path(work,"MendelianRandomization/DESCRIPTION"))
spec <- paste(desc[1,intersect(c("Imports","LinkingTo"),colnames(desc))],collapse=",")
deps <- trimws(strsplit(spec,",",fixed=TRUE)[[1]])
missing <- character()
for (entry in deps) {
  name <- sub("\\s*\\(.*","",entry)
  floor <- if (grepl(">=",entry,fixed=TRUE)) sub(".*>=\\s*([^ )]+).*","\\1",entry) else NULL
  if (!requireNamespace(name,quietly=TRUE) || (!is.null(floor) && utils::packageVersion(name)<floor))
    missing <- c(missing,name)
}
if (length(missing)) install.packages(unique(missing),repos=repo,lib=a[1],Ncpus=2,
                                      dependencies=c("Depends","Imports","LinkingTo"))
install.packages(a[2],repos=NULL,type="source",lib=a[1])
if (!file.exists(file.path(a[1],"MendelianRandomization","DESCRIPTION"))) stop("The original R package did not install")
"""

VERIFY = r"""
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
stopifnot(normalizePath(find.package("MendelianRandomization"))==normalizePath(file.path(a[1],"MendelianRandomization")))
stopifnot(requireNamespace("MendelianRandomization"),as.character(packageVersion("MendelianRandomization"))==a[3])
d <- read.dcf(file.path(a[1],"MendelianRandomization","DESCRIPTION"))
spec <- paste(d[1,intersect(c("Imports","LinkingTo"),colnames(d))],collapse=",")
deps <- trimws(strsplit(spec,",",fixed=TRUE)[[1]])
pkgs <- sort(unique(c("MendelianRandomization",sub("\\s*\\(.*","",deps))))
versions <- vapply(pkgs,function(p) as.character(packageVersion(p)),character(1))
write.table(data.frame(package=pkgs,version=versions),file.path(a[1],"mr-versions.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
"""
def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--release",choices=PINS,required=True)
    p.add_argument("--library",type=Path,required=True)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--repository",default="https://cloud.r-project.org",help="CRAN dependency repository or dated snapshot")
    p.add_argument("--archive",type=Path,help="Optional local copy of the pinned original source archive")
    a = p.parse_args()
    dest = a.library.resolve()
    if dest.exists():p.error("Use a new private library directory")
    dest.parent.mkdir(parents=True,exist_ok=True)
    name = "MendelianRandomization_" + a.release + ".tar.gz"
    with tempfile.TemporaryDirectory(dir=dest.parent) as t:
        tmp=Path(t)
        if a.archive is None:
            candidates = ["https://cran.r-project.org/src/contrib/Archive/MendelianRandomization/"+name,
                          "https://cran.r-project.org/src/contrib/"+name]
            archive=tmp/name
            for url in candidates:
                try:
                    with urllib.request.urlopen(url,timeout=90) as resp: data=resp.read()
                except OSError:continue
                archive.write_bytes(data)
                break
            else:raise RuntimeError("The pinned CRAN source is unavailable. Supply --archive with the verified release tarball.")
        else:archive=a.archive.resolve()
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=PINS[a.release]:
            raise ValueError("Original CRAN archive checksum mismatch")
        driver=tmp/"install.R";driver.write_text(INSTALL,encoding="utf8")
        dest.mkdir()
        env=dict(os.environ)
        # Users can supply existing private dependency libraries through R_LIBS_USER.
        env["R_LIBS_USER"]=str(dest)+(os.pathsep+env["R_LIBS_USER"] if env.get("R_LIBS_USER") else "")
        command=[a.rscript,"--vanilla",str(driver),str(dest),str(archive),a.release,a.repository]
        subprocess.run(command,env=env,check=True)
        # An installer may already have loaded an older recommended namespace such as
        # Matrix. Qualify the new library in a fresh, independent R process.
        driver.write_text(VERIFY,encoding="utf8")
        subprocess.run(command,env=env,check=True)
    print("Installed",a.release,"in",dest)
if __name__=="__main__":main()
