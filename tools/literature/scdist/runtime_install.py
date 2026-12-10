#!/usr/bin/env python3
"""Install the original scDist 1.1.5 R package into a fresh private prefix."""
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

SOURCE = "https://codeload.github.com/phillipnicol/scDist/tar.gz/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84"
DIGEST = "ceeabd863b1f5f3546ffb5d3e43322a2e9faf01090a70fa847544c06177923c8"
SUPPORT = "f8a89bd089f993433e61334a2e383eb3b5e09de17d73b467b9e0207e40fe7fc9"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def r(rscript, code, *args, env):
    subprocess.run([rscript, "--vanilla", "-e", code, *map(str, args)], env=env, check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix", type=Path, required=True, help="new private installation directory")
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", type=Path)
    source.add_argument("--download", action="store_true")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--dependency-bundle", type=Path, help="pinned Ubuntu Noble/R 4.6 supplement, see ORIGINAL-REFERENCES.json")
    ap.add_argument("--jobs", type=int, default=2)
    args = ap.parse_args()
    base = args.prefix.resolve()
    if base.exists() or args.jobs < 1:
        ap.error("--prefix must be new and --jobs positive")
    executable = shutil.which(args.rscript)
    if not executable:
        ap.error("Select the Rscript executable from an installed R distribution")
    base.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".scdist-install-",dir=base.parent) as stage:
        stage = Path(stage)
        archive = args.archive
        if args.download:
            archive = stage / "scDist-1.1.5.tar.gz"
            with urllib.request.urlopen(SOURCE, timeout=120) as response, archive.open("wb") as out:
                shutil.copyfileobj(response,out)
        if sha(archive) != DIGEST:
            raise ValueError("Unexpected SHA-256 for scDist v1.1.5. Restore the documented exact generation.")
        lib = stage / "lib"
        lib.mkdir()
        visible = os.environ.get("R_LIBS", "")
        # Keep writes and the fresh namespace probe inside this new prefix even if the
        # caller already has another scDist in a shared R_LIBS directory.
        env = dict(os.environ, R_LIBS_USER=str(lib),
                   R_LIBS=str(lib) + (os.pathsep + visible if visible else ""))
        if args.dependency_bundle:
            if sha(args.dependency_bundle) != SUPPORT:
                raise ValueError("Unexpected SHA-256 for the Ubuntu/R 4.6 dependency supplement")
            repo = stage / "repo"
            contrib = repo / "src" / "contrib"
            contrib.mkdir(parents=True)
            with zipfile.ZipFile(args.dependency_bundle) as bundle:
                records = json.loads(bundle.read("references.json"))
                for record in records:
                    name = record["file"]
                    if Path(name).name != name or not name.endswith(".tar.gz"):
                        raise ValueError("invalid package archive filename")
                    target = contrib / name
                    with bundle.open(name) as src, target.open("xb") as out:
                        shutil.copyfileobj(src,out)
                    if sha(target) != record["sha256"]:
                        raise ValueError("Package checksum mismatch for " + name)
            r(executable, """a<-commandArgs(TRUE); tools::write_PACKAGES(a[1], type="source")
              options(repos=c(CRAN=a[2]))
              packages<-available.packages(contriburl=contrib.url(a[2]),filters=character())
              installed<-installed.packages()
              need<-rownames(packages)[vapply(rownames(packages),function(p) {
                !(p %in% rownames(installed)) || installed[p,"Version"]!=packages[p,"Version"]
              }, logical(1))]
              if (length(need)) install.packages(need,lib=.libPaths()[1],
                destdir=a[3],Ncpus=as.integer(a[4]),dependencies=NA,INSTALL_opts=c("--no-docs","--no-html"))
              for (p in rownames(packages)) stopifnot(as.character(packageVersion(p))==
                as.character(package_version(packages[p,"Version"])))""",
              contrib,repo.as_uri(),stage,args.jobs,env=env)
        r(executable, """a<-commandArgs(TRUE); required<-c("ashr","Seurat","irlba","ggpubr","ggraph","lme4",
              "lmerTest","ggplot2","data.table","ggrepel")
            for (p in required) tryCatch(loadNamespace(p),error=function(e) stop("Install ",p," in a visible R library. ",conditionMessage(e)))
            install.packages(a[1],lib=a[2],repos=NULL,type="source",INSTALL_opts=c("--no-docs","--no-html"))""",
          archive.resolve(),lib,env=env)
        r(executable, """a<-commandArgs(TRUE); loadNamespace("scDist")
            stopifnot(as.character(packageVersion("scDist"))=="1.1.5",
                      normalizePath(find.package("scDist"))==normalizePath(file.path(a[1],"scDist")))
            p<-sort(loadedNamespaces()); vers<-vapply(p,function(k) as.character(packageVersion(k)), "")
            write.table(data.frame(package=p,version=vers),file=a[2],sep="\t",quote=FALSE,row.names=FALSE)
            cat(R.version.string,"\n",file=a[3])""",lib,stage/"versions.tsv",stage/"R.txt",env=env)
        base.mkdir()
        lib.rename(base / "lib")
        (stage / "versions.tsv").rename(base / "versions.tsv")
        (stage / "R.txt").rename(base / "R.txt")
        print("Installed scDist 1.1.5. Use --r-library",base / "lib")


if __name__ == "__main__":
    main()
