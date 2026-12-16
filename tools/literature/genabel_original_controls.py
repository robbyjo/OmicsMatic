#!/usr/bin/env python3
"""Compare actual GenABEL and the packaged route on the official course dataset."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","rscript","r-library","work","receipt"]:
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--java",default="java")
    args=ap.parse_args()
    w=args.work.resolve()
    w.mkdir(parents=True,exist_ok=False)
    jar=args.jar.resolve();r=args.rscript.resolve();lib=args.r_library.resolve()
    here=Path(__file__).resolve().parent
    env=dict(os.environ,R_LIBS_USER=str(lib),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    def run(command,expected=0):
        q=subprocess.run([str(t) for t in command],cwd=w,env=env,capture_output=True)
        if q.returncode!=expected:raise RuntimeError(f"{command}: {q.returncode}, expected {expected}: "+q.stderr.decode(errors="replace")[-950:])
        return q.stdout.decode(errors="replace")
    run([r,"--vanilla",here/"genabel_original_example.R"])
    with (w/"phenotypes.tsv").open() as f:rows=list(csv.DictReader(f,delimiter="\t"))
    alt=w/"factor.tsv"
    with alt.open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=[*rows[0],"chip"],delimiter="\t",lineterminator="\n")
        out.writeheader()
        for i,row in enumerate(reversed(rows)):
            row=dict(row,chip=str(i%3))
            if i==4:row["age"]="NA"
            out.writerow(row)
    base=[args.java,"-jar",jar,"genabel","polygenic-original","--no-config","--no-log"]
    common={"--trait":"height","--rscript":str(r),"--r-library":str(lib),"--write-inverse":"true"}
    cases=[("manual-symmetric","phenotypes.tsv","kinship.tsv","symmetric","sex,age","estimated"),
           ("manual-packed","phenotypes.tsv","source-ibs.tsv","lower","sex,age","estimated"),
           ("fixed","phenotypes.tsv","kinship.tsv","symmetric","age,sex","0.35"),
           ("fixed-zero","phenotypes.tsv","kinship.tsv","symmetric","age,sex","0"),
           ("intercept","phenotypes.tsv","kinship.tsv","symmetric","none","0.4"),
           ("categorical-reordered","factor.tsv","kinship.tsv","symmetric","age,chip,sex","0.6")]
    reports=[]
    for name,ph,kin,mode,covs,h in cases:
        ref=w/(name+".rds");dest=w/name
        run([r,"--vanilla",here/"genabel_original_direct.R",lib,w/ph,w/kin,mode,covs,h,ref])
        o=dict(common,**{"--phenotypes":w/ph,"--kinship":w/kin,"--out":dest})
        if mode=="lower":o["--kinship-format"]="genabel-lower"
        if covs!="none":o["--covariates"]=covs
        if "chip" in covs:o["--factors"]="chip"
        if h!="estimated":o["--fix-h2"]=h
        run([*base,*[v for kv in o.items() for v in kv]])
        def compare(ref):
            text=run([r,"--vanilla",here/"genabel_original_verify.R",dest,ref])
            keys="samples measured inverse_values named_rds_members fixed_effects NaN_grammar_plus missing_raw_residual nlm_code".split()
            return dict(zip(keys,map(int,text.strip().split("\t")),strict=True))
        stats=compare(ref)
        manual=name.startswith("manual-")
        if manual:assert stats==compare(w/"manual-data-class.rds")
        with (dest/"fit.tsv").open() as f:fit=next(csv.DictReader(f,delimiter="\t"))
        reports.append(dict(case=name,manual_gwaa_data_object_equal=manual,verified=stats,fit=fit,
              status=json.loads((dest/"analysis-status.json").read_bytes()),residuals_sha256=sha(dest/"residuals.tsv")))
    bad=w/"mismatch.tsv";lines=(w/"kinship.tsv").read_text().splitlines();bad.write_text("\n".join([lines[0].replace(rows[0]["id"],"other",1),*lines[1:]])+"\n")
    diag=[("missing-kinship",{"--kinship":w/"absent"},3),("missing-r",{"--rscript":w/"absent-r"},3),
          ("missing-library",{"--r-library":w/"absent-R-library"},3),("bad-h2",{"--fix-h2":"1.1"},2),
          ("bad-axis",{"--kinship":bad},2),("bad-factor",{"--covariates":"age","--factors":"chip"},2)]
    checks={}
    for name,over,code in diag:
        dest=w/name;o={**common,"--phenotypes":w/"phenotypes.tsv","--kinship":w/"kinship.tsv","--out":dest,**over}
        run([*base,*[v for kv in o.items() for v in kv]],code)
        checks[name]=json.loads((dest/"analysis-status.json").read_bytes())
        assert checks[name]["exit_code"]==code and not (dest/"polygenic.rds").exists()
    res={"jar_sha256":sha(jar),"original_release":"1.8-0","original_comparisons":len(reports),
         "cases":reports,"diagnostics":checks,"data_package":"GenABEL.data 1.0.0, ge03d2ex.clean",
         "marker_count":3507,"sample_count":116,"verifier":"Every fitted R member except the language call is identical; both calls must retain language type. Numeric exports include nonfinite states and the complete inverse covariance."}
    args.receipt.write_text(json.dumps(res,indent=2)+"\n")

if __name__=="__main__":
    main()
