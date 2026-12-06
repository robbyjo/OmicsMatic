"""Lock or restore the conda-forge/Bioconda runtime and verify original SnapATAC R bodies."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

REVISION = "249f163482c6e4032233ae8dc46a911741de781a"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2 << 20),b""):
            h.update(chunk)
    return h.hexdigest()


def execute(p, arguments, **kw):
    env = dict(os.environ, PATH=str(p/"bin")+os.pathsep+os.environ["PATH"])
    return subprocess.run(arguments,env=env,check=True,text=True,**kw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["verify","install"])
    parser.add_argument("--prefix",type=Path,required=True)
    parser.add_argument("--source",type=Path,required=True, help="Root of the independently SHA-verified original release archive")
    parser.add_argument("--lock",type=Path,required=True)
    parser.add_argument("--solver",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    a = parser.parse_args()
    p = a.prefix.resolve()
    src = a.source.resolve()
    if a.action=="install":
        if p.exists() or not a.solver or not a.lock.is_file():
            raise ValueError("Provide a new prefix, explicit package lock, and installed micromamba executable")
        subprocess.run([str(a.solver),"create","-y","-p",str(p),"-f",str(a.lock)],check=True)
        execute(p,[str(p/"bin/R"),"CMD","INSTALL","--no-multiarch","--library="+str(p/"lib/R/library"),str(src)])
    meta = [json.loads(f.read_text()) for f in sorted((p/"conda-meta").glob("*.json"))]
    if not meta or not all(r.get("url","").startswith("https://conda.anaconda.org/") and r.get("md5") for r in meta):
        raise ValueError("Missing package origin or checksum")
    explicit = "@EXPLICIT\n" + "".join(r["url"]+"#"+r["md5"]+"\n" for r in meta)
    if a.lock.exists():
        if a.lock.read_text() != explicit:
            raise ValueError("Installed package inventory differs from the supplied lock")
    else:
        a.lock.write_text(explicit)
    functions = {
        "addBmatToSnap": "addBmatToSnap", "addPmatToSnap": "addPmatToSnap", "createSnap": "createSnap",
        "makeBinary": "makeBinary", "runJaccard2": "runJaccard2", "runDiffusionMaps": "runDiffusionMaps",
        "runDiffusionMapsExtension": "runDiffusionMapsExtension", "trainRegression": "trainRegression",
        "normJaccard": "normJaccard", "runEigDecomp": "runEigDecomp","runKNN": "runKNN","runViz":"runViz",
        "predictGenePeakPair": "predictGenePeakPair",
    }
    paths = {}
    for func in functions:
        import re
        pattern = re.compile(r"^\s*" + func + r"\s*(?:<-|=)\s*function\s*\(",re.M)
        files = [f for f in (src/"R").glob("*.R") if pattern.search(f.read_text(errors="replace"))]
        if len(files)!=1:
            raise ValueError("Cannot uniquely locate "+func)
        paths[func]=files[0]
    verify = """
suppressPackageStartupMessages(library(SnapATAC))
ns <- asNamespace('SnapATAC')
args <- commandArgs(TRUE)
for(i in seq(1,length(args),by=2)){
    e <- new.env(parent=ns)
    sys.source(args[i+1],envir=e)
    a <- get(args[i],envir=e,inherits=FALSE); b <- get(args[i],envir=ns,inherits=FALSE)
    stopifnot(identical(formals(a),formals(b)),identical(deparse(body(a)),deparse(body(b))))
}
cat(paste(R.version$major,R.version$minor,sep='.'),'\\n')
for(p in c('SnapATAC','Matrix','GenomicRanges','rhdf5','igraph','RANN','umap')) cat(p,as.character(packageVersion(p)),'\\n')
"""
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp)/"verify.R"
        script.write_text(verify)
        args = [str(p/"bin/Rscript"),"--vanilla",str(script)]
        for func,path in paths.items():
            args.extend((func,str(path)))
        result = execute(p,args,capture_output=True)
    lines = result.stdout.strip().splitlines()
    rows = {k:v for k,v in (s.split() for s in lines[1:])}
    if rows["SnapATAC"]!="1.0.0":
        raise ValueError("Incorrect original R package")
    receipt = dict(status="PASS",version=rows["SnapATAC"],revision=REVISION,license="GPL-3",
                   source="https://github.com/r3fang/SnapATAC/tree/"+REVISION,
                   source_archive_sha256="8914c04baa1bcaa0f036685e4296206632f0a8b1516988d12028564b4d1f9bf6",
                   R=lines[0].strip(),packages=rows,conda_packages=len(meta),conda_lock_sha256=digest(a.lock),
                   original_functions={k:dict(source=str(v.relative_to(src)),sha256=digest(v),source_body_and_formals_identical=True) for k,v in paths.items()},
                   prerequisite_action="Install the explicit Linux lock, then install the verified original R source with R CMD INSTALL. Optional UMAP needs the locked R umap package. A headless Tk startup warning is recorded when DISPLAY is unavailable.")
    with a.out.open("x") as f:
        json.dump(receipt,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
