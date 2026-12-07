"""Compare DEXSeq results from the packaged application and independent original models, feature by feature."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

PLANS={"pasilla":("treated","untreated","type"),"pasilla-historical":("treated","untreated","type"),"airway":("untrt","trt","cell"),"transcript":("Fibroblasts","hESC",None)}
MISSING=("", "NA","NaN")
def sha(path):
    with path.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()

def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def main_job(args):
    root,out,jar,library,dataset,profile=args
    ref,test,cov=PLANS[dataset];original_name="pasilla" if dataset=="pasilla-historical" else dataset
    data=root/"inputs"/original_name;direct=root/"direct"/("pasilla-matrix" if dataset=="pasilla" else original_name)/profile
    dest=out/dataset/profile;explicit=profile=="covariate";standard=profile=="standard";nofold=profile=="unfiltered"
    flags=["--profile","p201" if nofold else "standard","--fold-changes",str(not nofold).lower(),"--independent-filtering",str(standard).lower()]
    if dataset=="pasilla-historical":flags+=["--exon-reference","this"]
    if explicit:flags+=["--covariates",cov]
    if nofold:flags+=["--abundance",str(data/"abundance.tsv"),"--correct-abundance","false"]
    if not dest.exists():
        dest.parent.mkdir(parents=True,exist_ok=True)
        cmd=["java","-jar",str(jar),"dexseq","original","--counts",str(data/"counts.tsv"),"--samples",str(data/"samples.tsv"),
             "--reference",ref,"--test",test,"--r-library",str(library),"--rscript","/usr/bin/Rscript","--release","1.58.0","--out",str(dest),*flags]
        with (dest.parent/(profile+".log")).open("w") as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    state=json.loads((dest/"analysis-status.json").read_text())
    if state["status"] not in ("completed","completed-with-warnings"):raise ValueError(f"{dataset}/{profile} returned {state!r}")
    x=table(direct/"results.tsv");y=table(dest/"results.tsv")
    def keyed(z):return {(r["groupID"],r["featureID"]):r for r in z}
    a,b=keyed(x),keyed(y)
    if a.keys()!=b.keys() or len(x)!=len(y) or len(x)!=len(a):raise ValueError(f"{dataset}/{profile} rows differ")
    keys=["exonBaseMean","dispersion","stat","pvalue","padj"]
    if not nofold:keys += [ref,test,"log2fold_"+test+"_"+ref]
    if not set(keys)<=x[0].keys() or not set(keys)<=y[0].keys():raise ValueError(f"Scientific columns missing: {list(y[0])!r}")
    metrics={}
    def check(field,x,y):
        s=metrics.setdefault(field,dict(finite=0,undefined=0,max_absolute_error=0.))
        if x in MISSING or y in MISSING:
            if not (x in MISSING and y in MISSING):raise ValueError(f"Missing mismatch {field}, {x} != {y}")
            s["undefined"]+=1;return
        xv,yv=float(x),float(y)
        tol=1e-300 if field in ("pvalue","padj","qvalue") else 1e-11
        if not math.isclose(xv,yv,rel_tol=1e-10,abs_tol=tol):raise ValueError(f"{dataset}/{profile} {field}: {x} != {y}")
        s["finite"]+=1;s["max_absolute_error"]=max(s["max_absolute_error"],abs(xv-yv))
    for k in a:
        for field in keys:check(field,a[k][field],b[k][field])
    g1={r["groupID"]:r["qvalue"] for r in table(direct/"gene-qvalues.tsv")};g2={r["groupID"]:r["qvalue"] for r in table(dest/"per-gene.tsv")}
    if g1.keys()!=g2.keys():raise ValueError("Per-gene q-value group sets differ")
    for key in g1:check("qvalue",g1[key],g2[key])
    size=table(direct/"size-factors.tsv")
    sf={r["sample_id"]:r["size_factor"] for r in size if r["assay"]=="this"}
    package_sf={r["sample_id"]:r["size_factor"] for r in table(dest/"size-factors.tsv")}
    if sf.keys()!=package_sf.keys():raise ValueError(f"Sample IDs differ: {list(sf)!r} vs {list(package_sf)!r}")
    for k in sf:check("size_factor",sf[k],package_sf[k])
    for f in ("fit.rds","results.rds"):
        if not (dest/"original"/f).stat().st_size:raise ValueError("Missing complete R fit")
    rscript=r"""
args<-commandArgs(TRUE);suppressPackageStartupMessages(library(DEXSeq))
a<-readRDS(file.path(args[1],"results.rds"));b<-readRDS(file.path(args[2],"original/results.rds"))
getkey<-function(s)paste(s$groupID,s$featureID,sep="\r")
ix<-match(getkey(a),getkey(b));stopifnot(!anyNA(ix),!anyDuplicated(ix))
cols<-args[-(1:2)];d<-lapply(cols,function(k){
 x<-as.numeric(a[[k]]);y<-as.numeric(b[[k]][ix])
 stopifnot(identical(is.na(x),is.na(y)),isTRUE(all.equal(x,y,tolerance=1e-12)))
 ok<-is.finite(x)
 list(field=k,finite=sum(ok),undefined=sum(!ok),max_absolute_difference=if(any(ok))max(abs(x[ok]-y[ok])) else 0)
})
g<-perGeneQValue(a);h<-perGeneQValue(b);stopifnot(identical(names(g),names(h)),isTRUE(all.equal(g,h,tolerance=1e-12)))
fit<-readRDS(file.path(args[1],"fit.rds"));pack<-readRDS(file.path(args[2],"original/fit.rds"))
stopifnot(identical(unname(as.matrix(counts(fit))),unname(as.matrix(counts(pack))[ix,,drop=FALSE])),identical(as.numeric(sizeFactors(fit)),as.numeric(sizeFactors(pack))))
cat(jsonlite::toJSON(list(source_statistics=d,exact_complete_count_assay=TRUE,exact_all_size_factors=TRUE,
    qvalues_exact=identical(g,h),max_gene_q_difference=max(abs(g-h))),auto_unbox=TRUE,digits=17))
"""
    object_check=json.loads(subprocess.check_output(["/usr/bin/Rscript","--vanilla","-e",rscript,str(direct),str(dest),*keys],
            env=dict(os.environ,R_LIBS_USER=str(library),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")))
    return dict(dataset=dataset,profile=profile,r_object_comparison=object_check,status=state["status"],bins=len(x),genes_with_qvalues=len(g1),
                features_in_same_order=list(a)==list(b),fields=metrics,direct_summary=json.loads((direct/"summary.json").read_text()))

def main(root,jar,library,out,receipt):
    out.mkdir(exist_ok=True);stamp=out/"artifact.sha256";jarhash=sha(jar)
    if stamp.exists() and stamp.read_text().strip()!=jarhash:raise ValueError("Use a new output directory for new artifact")
    stamp.write_text(jarhash+"\n")
    jobs=[(root,out,jar,library,dataset,profile) for dataset in PLANS for profile in ("standard","unfiltered" if dataset=="transcript" else "covariate")]
    def run(job):
        try:
            record=main_job(job);print(job[-2:],"PASS",flush=True);return record
        except Exception as e:
            print(job[-2:],"FAIL",str(e),flush=True);return dict(dataset=job[-2],profile=job[-1],error=str(e))
    with ThreadPoolExecutor(max_workers=3) as exe:rows=list(exe.map(run,jobs))
    if any("error" in r for r in rows):raise ValueError("Original comparison failed, see log")
    checks=[v for row in rows for v in row["fields"].values()]
    receipt.write_text(json.dumps(dict(status="PASS",release="1.58.0",jar_sha256=jarhash,comparisons=rows,
        finite_values=sum(v["finite"] for v in checks),undefined=sum(v["undefined"] for v in checks),max_absolute_error=max(v["max_absolute_error"] for v in checks)),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["root","jar","library","out","receipt"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.root.resolve(),a.jar.resolve(),a.library.resolve(),a.out.resolve(),a.receipt)
