#!/usr/bin/env python3
"""Install the pinned original CRAN ggplot2 release in a new private R library."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

RELEASES = {
    "3.4.2": ("2023-05-15", "70230aa70a2c6f844fc41dd93e5f62af6859dfed390026ae58f223637e5283ca"),
    "4.0.3": ("2026-05-01", "690224bd61642b6222adb109470988e87f786e193cca77a15c0923cf9da73fa5"),
}
INSTALL = """
a <- commandArgs(TRUE)
.libPaths(c(a[1],.Library),include.site=FALSE)
repo <- paste0("https://packagemanager.posit.co/cran/",a[3])
db <- available.packages(repos=repo)
if (!"ggplot2" %in% rownames(db)) stop("Dependency snapshot unavailable: ",repo)
deps <- tools::package_dependencies("ggplot2",db=db,which=c("Depends","Imports","LinkingTo"),recursive=TRUE)[[1]]
need <- intersect(setdiff(deps,rownames(installed.packages(lib.loc=.Library))),rownames(db))
if (length(need)) install.packages(need,lib=a[1],repos=repo,Ncpus=3)
install.packages(a[2],repos=NULL,type="source",lib=a[1])
stopifnot(normalizePath(find.package("ggplot2"))==normalizePath(file.path(a[1],"ggplot2")))
stopifnot(requireNamespace("ggplot2"),as.character(packageVersion("ggplot2"))==a[4])
write.table(as.data.frame(installed.packages(lib.loc=a[1])[,c("Package","Version","Built")]),
            file.path(a[1],"installed-versions.tsv"),sep="\\t",quote=FALSE,row.names=FALSE)
"""
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", choices=RELEASES, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    library = args.library.resolve()
    if library.exists():
        parser.error("Choose a new, absent private library directory")
    date, expected = RELEASES[args.release]
    name = "ggplot2_" + args.release + ".tar.gz"
    url = "https://cran.r-project.org/src/contrib/Archive/ggplot2/" + name
    library.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=library.parent) as directory:
        archive = Path(directory) / name
        with urllib.request.urlopen(url,timeout=90) as source:
            archive.write_bytes(source.read())
        if hashlib.sha256(archive.read_bytes()).hexdigest() != expected:
            raise RuntimeError("CRAN source checksum mismatch")
        env = dict(os.environ, R_LIBS_USER=str(library), R_LIBS_SITE=str(library))
        library.mkdir()
        runner = Path(directory) / "install.R"
        runner.write_text(INSTALL,encoding="utf8")
        subprocess.run([args.rscript,"--vanilla",str(runner),str(library),str(archive),date,args.release],env=env,check=True)
    print("Installed ggplot2",args.release,"in",library)

if __name__=="__main__":
    main()
