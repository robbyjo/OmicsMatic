"""Compare source and packaged likelihoods and every posterior mixture responsibility."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from study_package import table, numeric, difference


R = """
args <- commandArgs(trailingOnly=TRUE)
fit <- readRDS(args[1])
p <- t(ashr::comp_postprob(fit$fitted_g, fit$data))
names <- read.delim(args[2],stringsAsFactors=FALSE)$id
colnames(p) <- paste0("component_",seq_len(ncol(p)))
tab <- data.frame(id=names,p,check.names=FALSE)
write.table(tab,args[3],sep="\\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(loglik=ashr::get_loglik(fit),logLR=ashr::get_logLR(fit)),args[4],
            sep="\\t",quote=FALSE,row.names=FALSE)
"""


def main(a):
    with a.jar.open("rb") as stream:sha=hashlib.file_digest(stream,"sha256").hexdigest()
    if sha!=a.sha256:raise ValueError("JAR fingerprint mismatch")
    a.out.mkdir(parents=True)
    result={}
    for family in ("platelet","panglao","enrichr"):
        dest=a.out/family
        dest.mkdir()
        data=a.fits/(family+"-input.tsv")
        env=dict(os.environ,R_LIBS_USER=str(a.r_library))
        raw_weights=dest/"direct-r-weights.tsv"
        raw_likelihood=dest/"direct-r-likelihood.tsv"
        subprocess.run([a.rscript,"--vanilla","-e",R,str(a.fits/(family+"-ash.rds")),str(data),str(raw_weights),
                        str(raw_likelihood)],env=env,check=True)
        wanted=table(raw_weights)
        wlik=table(raw_likelihood)[0]
        result[family]={}
        for op in ("fit","original"):
            out=dest/op
            cmd=["java","-jar",str(a.jar),"ashr",op,"--input",str(data),"--out",str(out)]
            if op=="fit":cmd+=["--responsibilities","true"]
            else:cmd+=["--rscript",str(a.rscript),"--r-library",str(a.r_library),"--posterior-weights","true"]
            subprocess.run(cmd,check=True)
            got=table(out/("responsibilities.tsv" if op=="fit" else "posterior-weights.tsv"))
            actual_lik=table(out/("likelihood.tsv" if op=="fit" else "fit-summary.tsv"))[0]
            if [r["id"] for r in got]!=[r["id"] for r in wanted]:raise ValueError("Changed row order")
            expected_cols=[k for k in wanted[0] if k!="id"]
            cols=[k for k in got[0] if k!="id"]
            if len(cols)!=len(expected_cols):raise ValueError("Changed component grid")
            errors=[difference(numeric(x[j]),numeric(y[k])) for x,y in zip(wanted,got) for j,k in zip(expected_cols,cols)]
            lerrors={key:difference(numeric(wlik[key]),numeric(actual_lik[key])) for key in wlik}
            if max(errors)>1e-9 or max(lerrors.values())>1e-9:raise ValueError((family,op,max(errors),lerrors))
            sums=[sum(numeric(x[c]) for c in cols) for x in got]
            result[family][op]={"components":len(cols),"row_component_values":len(errors),
                "max_component_error":max(errors),"loglik":actual_lik["loglik"],"logLR":actual_lik["logLR"],
                "absolute_likelihood_errors":lerrors,"nonunit_row_sums":[{"row":r["id"],"sum":s}
                    for r,s in zip(got,sums) if math.isfinite(s) and abs(s-1)>1e-8]}
    a.receipt.write_text(json.dumps({"status":"PASS","jar_sha256":sha,"comparison":result},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","r-library","fits","out","receipt"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--rscript",type=Path,default=Path("/usr/bin/Rscript"))
    p.add_argument("--sha256",required=True)
    main(p.parse_args())
