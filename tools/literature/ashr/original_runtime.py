"""Confirm the original CRAN package, R namespace, runtime and optional optimizer behavior."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess

VERSION="2.2-63"
CRAN_SHA="7fa1957ed3cf0f1f20939b6ebf71fc04ab983ca77616f7b80ce9e9e6fad457c9"
SHARED=Path.home()/".local/opt/omicsmatic/cause/1.2.0/library"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


NAMESPACE = """
library(ashr)
n <- asNamespace("ashr")
names <- sort(ls(n, all.names=TRUE))
for (k in names) {
    fn <- get(k,envir=n,inherits=FALSE)
    if (is.function(fn)) {
        cat(paste0("FUNCTION ",k,"\\n"),paste(deparse(formals(fn),width.cutoff=500),collapse="\\n"),"\\n",
            paste(deparse(body(fn),width.cutoff=500),collapse="\\n"),"\\n",sep="")
    }
}
"""
VERSIONS = """
library(ashr)
pkgs <- c("ashr","mixsqp","truncnorm","SQUAREM","etrunct","invgamma","Rcpp","RcppArmadillo","Matrix","irlba","DESeq2")
out <- lapply(pkgs, function(n) list(name=n,version=as.character(packageVersion(n)),path=find.package(n)))
cat(jsonlite::toJSON(list(R=R.version.string,packages=out),auto_unbox=TRUE))
"""
OPTIONAL = """
library(ashr)
x <- read.delim(commandArgs(trailingOnly=TRUE)[1])
fit <- ash(x$betahat,x$sebetahat,mixcompdist="normal",mixsd=c(.25,.5,1,2),optmethod="cxxMixSquarem")
cat("completed",nrow(fit$result),"rows\\n")
"""


def portable_path(path, work):
    absolute=Path(path).resolve()
    for prefix,label in ((work/"rebuilt","$REBUILT_R_LIBRARY"),(SHARED,"$R_LIBS_USER"),
                         (Path("/usr/local/lib/R/site-library"),"$R_SITE_LIBRARY"),
                         (Path("/usr/lib/R/site-library"),"$R_SYSTEM_SITE_LIBRARY"),
                         (Path("/usr/lib/R/library"),"$R_HOME/library")):
        if absolute.is_relative_to(prefix):
            return label+"/"+absolute.relative_to(prefix).as_posix()
    return "$R_LIBRARY/"+absolute.name


def probe(runtime, panel, name, work):
    env=dict(os.environ,R_LIBS_USER=runtime,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    call=["Rscript","--vanilla","-e"]
    code=subprocess.check_output(call+[NAMESPACE],env=env)
    ver=json.loads(subprocess.check_output(call+[VERSIONS],env=env))
    package=Path(ver["packages"][0]["path"])
    for item in ver["packages"]:
        item["path"]=portable_path(item["path"],work)
    with (work/(name+"-squarem.log")).open("wb") as output:
        response=subprocess.run(call+[OPTIONAL,str(panel)],env=env,stdout=output,stderr=subprocess.STDOUT,timeout=120)
    messages=(work/(name+"-squarem.log")).read_text(errors="replace").splitlines()
    return dict(versions=ver,namespace_signature_sha256=hashlib.sha256(code).hexdigest(),
                namespace_functions=sum(line.startswith(b"FUNCTION ") for line in code.splitlines()),
                package_files={p:digest(package/p) for p in ["DESCRIPTION","NAMESPACE","libs/ashr.so","R/ashr.rdb","R/ashr.rdx"]},
                optional_cxxMixSquarem=dict(returncode=response.returncode,
                     caught_segfault=any("caught segfault" in x for x in messages),
                     completed_rows=next((x.strip() for x in messages if x.startswith("completed")),None)))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--rebuild",action="store_true",help="Build a fresh private copy before comparison.")
    args=ap.parse_args()
    root=args.root.resolve();archive=root/"refs/ashr_2.2-63.tar.gz"
    if digest(archive)!=CRAN_SHA:
        raise ValueError("Unverified CRAN source")
    rebuilt=root/"rebuilt"
    if args.rebuild:
        rebuilt.mkdir(exist_ok=False)
        subprocess.run(["R","CMD","INSTALL","--library="+str(rebuilt),str(archive)],check=True,
                       env=dict(os.environ,R_LIBS_USER=str(SHARED)))
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    panel=root/"original-final/panel.tsv"
    shared=probe(str(SHARED),panel,"shared",root)
    fresh=probe(str(rebuilt)+":"+str(SHARED),panel,"rebuilt",root)
    if not (shared["namespace_signature_sha256"]==fresh["namespace_signature_sha256"] and
            shared["namespace_functions"]==fresh["namespace_functions"] and
            shared["versions"]["packages"][0]["version"]==fresh["versions"]["packages"][0]["version"]=="2.2.63"):
        raise ValueError("Original shared and source-rebuilt package differ")
    original_tests=json.loads((root/"CRAN-QUALIFICATION.json").read_text())
    result=dict(status="PASS",source_sha256=CRAN_SHA,upstream_release="cba7ded0d9ca0d7843dfe7ca3eecabde1202aa20",
                cran_source_release="4a2b36250ed24dbbc56fc4e9364146a1f9ee80b9",primary=shared,rebuilt=fresh,
                source_test_suite=original_tests["totals"],source_test_cases=len(original_tests["tests"]),
                source_test_diagnostics=original_tests["details"])
    args.out.write_text(json.dumps(result,indent=2)+"\n")
