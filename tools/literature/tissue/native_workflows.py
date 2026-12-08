"""Validate TISSUE's ten-fold SpaGE tutorial and multiple-imputation tests against source."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from native_compare import matrix, sha

def run(java,cmd,out,log):
    with log.open("w") as stream:
        subprocess.run(java+cmd+["--out",str(out)],stdout=stream,stderr=subprocess.STDOUT,check=True)

def diff(x,y):
    a=np.asarray(x,dtype=float);b=np.asarray(y,dtype=float)
    mask=np.isfinite(a)&np.isfinite(b);delta=abs(a[mask]-b[mask])
    return {"values":int(a.size),"nonfinite_status_differences":int((np.isnan(a)!=np.isnan(b)).sum()+
               (np.isposinf(a)!=np.isposinf(b)).sum()+(np.isneginf(a)!=np.isneginf(b)).sum()),
            "max_abs":float(delta.max()) if len(delta) else 0,"above_1e-7":int((delta>1e-7).sum())}

def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    java=["java","-Xmx3g","-jar",str(a.jar),"tissue"]
    if a.mode=="crossfit":
        source=a.tutorial/"predict-input"
        files=[source/n for n in ["reference.tsv","spatial.tsv","targets.txt","pre-shuffle.txt"]]
        run(java,["predict-spage","--reference",str(files[0]),"--spatial",str(files[1]),"--targets",str(files[2]),
                  "--calibration-genes",str(files[3]),"--n-pv","10","--folds","10","--seed","444","--initial-seed","0"],
            a.out/"native",a.out/"native.log")
        direct=a.tutorial/"full/predicted.tsv"; pred=matrix(a.out/"native/predictions.tsv"); oracle=matrix(direct)
        assert pred.index.equals(oracle.index) and pred.columns.equals(oracle.columns)
        r={"comparison":diff(pred,oracle),"per_gene":{g:diff(pred[g],oracle[g]) for g in pred},
           "cells":len(pred),"genes":len(pred.columns),"folds":10,"initial_seed":0,"shuffle_seed":444,
           "columns":pred.columns.tolist(),"direct_sha256":sha(direct)}
    else:
        tag=a.profile;size="full" if tag.endswith("full") else "small";inputs=a.tutorial/size
        files=[inputs/"predicted.tsv",inputs/"conditions.tsv",a.state]
        cmd=["mi-ttest","--predicted",str(files[0]),"--fit",str(a.fit),"--conditions",str(files[1]),
             "--rng-state",str(a.state),"--group1","A","--group2","B","--n-imputations",str(a.reps),"--symmetric","false"]
        run(java,cmd,a.out/"native",a.out/"native.log")
        x=pd.read_csv(a.out/"native/mi.tsv",sep="\t",index_col="gene")
        oracle=a.original/"mi.tsv";y=pd.read_csv(oracle,sep="\t",index_col=0)
        assert x.index.equals(y.index)
        metrics={}
        for k in ["poolmean","varw","varb","tstat","pvalue"]:
            matches=[c for c in y.columns if k in c.lower()]
            assert len(matches)==1,(k,y.columns.tolist())
            metrics[k]=diff(x[k],y[matches[0]])
        r={"profiles":metrics,"genes":len(x),"imputations":a.reps,"direct_sha256":sha(oracle)}
    r.update(mode=a.mode,jar_sha256=sha(a.jar),input_sha256={p.name:sha(p) for p in files})
    observed=[r["comparison"]] if a.mode=="crossfit" else list(r["profiles"].values())
    r["status"]="PASS" if all(v["above_1e-7"]==v["nonfinite_status_differences"]==0 for v in observed) else "DISCREPANCY"
    (a.out/"comparison.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(a.out.name,r["status"],observed)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["crossfit","mi"])
    for key in ["jar","out","tutorial","fit","original","state"]:
        p.add_argument("--"+key,type=Path,required=key in ["jar","out","tutorial"])
    p.add_argument("--reps",type=int,default=100)
    p.add_argument("--profile",default="p009-full")
    main(p.parse_args())
