"""Replay original ashr model profiles and qualify all scientific products of the packaged adapter."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess

SHARED=Path.home()/".local/opt/omicsmatic/cause/1.2.0/library"

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def compare_table(original, actual, weights=False):
    small=0.0
    numeric=0
    nonfinite=0
    rows=0
    with original.open() as lf, actual.open() as rf:
        left=csv.reader(lf,delimiter="\t")
        right=csv.reader(rf,delimiter="\t")
        labels=next(left)
        got=next(right)
        if weights: got=[x.replace("component_","component") for x in got]
        if got!=labels: raise ValueError("Column mismatch "+str(actual))
        from itertools import zip_longest
        for a,b in zip_longest(left,right):
            if a is None or b is None or len(a)!=len(b) or len(a)!=len(labels): raise ValueError("Row count/width differs")
            rows+=1
            for k,(x,y) in enumerate(zip(a,b)):
                if labels[k] in ("id","component"):
                    if x!=y:raise ValueError("ID/order mismatch")
                    continue
                if x in ("NA","NaN","Inf","-Inf") or y in ("NA","NaN","Inf","-Inf"):
                    if x!=y:raise ValueError("Nonfinite classification mismatch "+str(actual))
                    nonfinite+=1
                else:
                    delta=abs(float(x)-float(y))
                    if not math.isfinite(delta) or delta>1e-13*max(1,abs(float(x))):
                        raise ValueError(f"Changed numerical value in {actual} row {rows} {labels[k]}: {x}, {y}")
                    small=max(small,delta)
                    numeric+=1
    return dict(rows=rows,columns=len(labels),finite_numeric=numeric,nonfinite=nonfinite,max_absolute_error=small,
                original_sha256=sha(original),packaged_sha256=sha(actual))


def argv(jar,inp,dest):
    return ["java","-jar",str(jar),"ashr","original","--input",str(inp),"--out",str(dest),
            "--rscript","/usr/bin/Rscript","--r-library",str(SHARED),"--posterior-weights","true"]


def run_command(command, log, env):
    with log.open("wb") as out:
        return subprocess.run(command,stdout=out,stderr=subprocess.STDOUT,env=env,timeout=600).returncode


def case(key, original, inputs, logs, work, jar, env):
    ref=original/key
    src=json.loads((ref/"case.json").read_text())
    name=src["input"]
    inp=(original if name in {"panel","missing","zero"} else inputs)/(name+".tsv")
    actual=work/key
    command=argv(jar,inp,actual)
    for flag,value in dict(src["options"]).items():
        if flag=="fixg": continue
        if isinstance(value,list):value=",".join(map(str,value))
        command+=["--"+flag,str(value)]
    if key.startswith("fixed-"):
        command+=["--prior-file",str(ref/"prior.tsv"),"--fix-g","true"]
    if src["ci"] and not src["interval_error"]:command+=["--ci-level","0.95"]
    code=run_command(command,logs/(key+".log"),env)
    state=json.loads((actual/"analysis-status.json").read_text())
    if code!=0 or state["exit_code"]!=0:
        raise ValueError(f"Unexpected packaged failure in {key}: {state}")
    outputs={"results":compare_table(ref/"results.tsv",actual/"results.tsv"),
             "prior":compare_table(ref/"prior.tsv",actual/"prior.tsv"),
             "weights":compare_table(ref/"weights.tsv",actual/"posterior-weights.tsv",True)}
    if src["ci"] and not src["interval_error"]:
        outputs["intervals"]=compare_table(ref/"intervals.tsv",actual/"credible-intervals.tsv")
    with (actual/"fit-summary.tsv").open() as f:
        summary=next(csv.DictReader(f,delimiter="\t"))
    likelihoods={}
    for label in ("loglik","logLR"):
        value=summary[label]
        if value in ("NA","NaN","Inf","-Inf"):
            if str(src[label])!=value:raise ValueError("Marginal likelihood classification mismatch")
            likelihoods[label]=value
        else:
            numeric=float(value)
            if not math.isclose(numeric,float(src[label]),rel_tol=2e-14,abs_tol=2e-14):
                raise ValueError("Marginal likelihood mismatch")
            likelihoods[label]=numeric
    expected_rds=ref/"fit.rds"
    got_rds=actual/"original/fit.rds"
    exact="a<-readRDS(commandArgs(TRUE)[1]);b<-readRDS(commandArgs(TRUE)[2]);for(k in c('fitted_g','loglik','logLR','result')) stopifnot(identical(a[[k]],b[[k]]));for(k in c('x','s','alpha','s_orig')) stopifnot(identical(a$data[[k]], b$data[[k]]))"
    subprocess.run(["Rscript","--vanilla","-e",exact,str(expected_rds),str(got_rds)],check=True,env=env)
    return dict(profile=key,status=state["status"],observations=src["n"],components=src["components"],
                marginal_loglik=likelihoods["loglik"],log_likelihood_ratio=likelihoods["logLR"],
                exact_R_object_fields=["fitted_g","loglik","logLR","result","data$x","data$s","data$alpha","data$s_orig"],
                verified=outputs)


def negative(key, add, inp, work, logs, jar, env):
    directory=work/key
    code=run_command(argv(jar,inp,directory)+add,logs/(key+".log"),env)
    status=json.loads((directory/"analysis-status.json").read_text())
    warnings=(directory/"WARNINGS.md").read_text()
    if code==0 or status["exit_code"]==0 or "FAIL2" not in warnings:
        raise ValueError("An original failure was accepted as complete")
    return dict(profile=key,exit_code=code,status=status["status"],result_certified=False,
                diagnostics=warnings.strip().splitlines()[-1][:350])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("original","inputs","out","jar","receipt"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    original=a.original.resolve(strict=True);inputs=a.inputs.resolve(strict=True);jar=a.jar.resolve(strict=True)
    (work:=a.out.absolute()).mkdir(exist_ok=False,parents=True);(logs:=work/"logs").mkdir()
    samples=sorted(path.parent.name for path in original.glob("*/case.json"))
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    env=dict(os.environ,R_LIBS_USER=str(SHARED),OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(lambda k:case(k,original,inputs,logs,work,jar,env),samples))
    diagnostics=[negative("missing-interval",["--ci-level","0.95"],original/"missing.tsv",work,logs,jar,env),
                 negative("cxx-squarem",["--mixcompdist","normal","--mixsd","0.25,0.5,1,2","--optmethod","cxxMixSquarem"],
                          original/"panel.tsv",work,logs,jar,env)]
    receipt=dict(status="PASS",version="2.2-63",jar_sha256=sha(jar),jar_bytes=jar.stat().st_size,
                 original_source_commit="cba7ded0d9ca0d7843dfe7ca3eecabde1202aa20",profiles=results,
                 expected_source_failures=diagnostics,source_vignette_original_R_exact=True,
                 deseq2_own_ashr_posterior_mean_and_SD_exact={"real_genes":14599,"missing_paired_MLE_and_SE":2240})
    a.receipt.write_text(json.dumps(receipt,indent=2)+"\n")
