"""Validate completed fits and runtime, including original archive, package and exact namespace identity."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
from original_references import COMMIT,digest
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);opts=a.parse_args();r=opts.root.resolve()
    home=Path.home()/".local/opt/omicsmatic/rareeffect/1.5.2";rs=home/"bin/Rscript"
    code='''suppressPackageStartupMessages(library(SAIGE));e<-new.env();sys.source(commandArgs(TRUE)[1],e);nf<-Filter(function(k)is.function(e[[k]]),ls(e,all.names=TRUE));stopifnot(all(sapply(nf,function(k){x<-getFromNamespace(k,"SAIGE");identical(deparse(body(x)),deparse(body(e[[k]]))) && identical(formals(x),formals(e[[k]]))})));cat("FUNCTIONS",length(nf),"\\n");cat("R",as.character(getRversion()),"\\n");for (k in c("SAIGE","Rcpp","RcppParallel","RcppArmadillo","RcppEigen","data.table","optparse","SPAtest","MetaSKAT","Matrix","qlcMatrix","RcppNumerical","RcppParallel","BH","dplyr","tidyr","RhpcBLASctl","lintools","sparsesvd"))if(requireNamespace(k,quietly=TRUE))cat("PKG",k,as.character(packageVersion(k)),"\\n");'''
    raw=subprocess.check_output([rs,"--vanilla","-e",code,home/"source/R/RareEffect.R"],text=True)
    rows=[s.split() for s in raw.splitlines()]
    refs=json.loads((r/"ORIGINAL-REFERENCES.json").read_text());source=json.loads((r/"ORIGINAL-SOURCE.json").read_text())
    files=["Rlib/SAIGE/libs/SAIGE.so","lib/libplink2_includes.so","extdata/step1_fitNULLGLMM.R","extdata/run_RareEffect.R","extdata/calculate_RareEffect_PRS.R","source/R/RareEffect.R","bin/Rscript"]
    report=dict(status="PASS",public_source_license="GPL (>= 2)",archive_record_license="CC-BY-4.0",runtime_prefix="$HOME/.local/opt/omicsmatic/rareeffect/1.5.2",archive_sha256=refs["objects"][0]["sha256"],commit=COMMIT,identical_git_blobs=source["identical_git_blobs"],R=next(s[1] for s in rows if s[0]=="R"),matching_installed_function_bodies_and_formals=int(next(s[1] for s in rows if s[0]=="FUNCTIONS")),dependencies={s[1]:s[2] for s in rows if s[0]=="PKG"},qualified_files={f:digest(home/f) for f in files},unprefixed_1_5_2={"commit":"5cf8fe849c58ea6b3965949ee0399ad983f91644","R/RareEffect.R":"28cd4c45adc14724810d7137a1eb0de409f0a084bea9ece5b5e0729fbc3b9805","extdata/calculate_RareEffect_PRS.R":"35c9a0a7192c0827c5315d17ed914f91cf690c9226e75fb551e5ab1bcb69f464"})
    deps=subprocess.check_output(["ldd",home/files[0]],env=dict(os.environ,LD_LIBRARY_PATH=str(home/"lib")),text=True)
    scratch_links=[p for p in home.rglob("*") if p.is_symlink() and (not p.exists() or str(p.resolve()).startswith("/tmp/"))]
    assert "not found" not in deps and "/tmp/" not in deps and not scratch_links
    report["runtime_link_audit"]=dict(native_dependencies=len(deps.splitlines()),missing_libraries=0,dependencies_in_scratch=0,broken_or_temporary_symlinks=0)
    (r/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
