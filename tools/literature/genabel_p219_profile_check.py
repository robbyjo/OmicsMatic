#!/usr/bin/env python3
"""Evaluate the published GenABEL eigenvalue floor independently at each reported h²."""
import argparse
import json
from pathlib import Path
import numpy as np
from genabel_p219_blocks import build_design, rows
from genabel_p219_models import cases, key
from genabel_p219_compare import diff, numbers


def check(stage):
    cohort=json.loads((stage/"P219-SKIN-COHORT.json").read_text())
    d=rows(stage/"inputs/phenotypes.tsv");ids=[q["id"] for q in d];out=[]
    for model in cases(cohort):
        trait,design,fixed,relation=model
        X=build_design(d,design)[1];y=numbers(d,trait)
        k=rows(stage/"inputs"/(relation+".tsv"));A=2*np.array([[float(row[s]) for s in ids] for row in k])
        i,j=np.where(np.triu(A,1)>0);n=len(y)
        for route in ("native","stock"):
            path=stage/route/key(model)
            f=rows(path/"fit.tsv")[0];h=float(f["h2"])
            # Enforce the same reported h² and symmetrically adjust only tiny eigenvalues.
            plus=1-h+h*(1+A[i,j]);minus=1-h+h*np.maximum(1-A[i,j],1e-8)
            def transform(z,power):
                r=z.copy()
                p,m=plus**power,minus**power
                if z.ndim>1:p=p[:,None];m=m[:,None]
                common=(z[i]+z[j])*p;difference=(z[i]-z[j])*m
                r[i]=.5*(common+difference);r[j]=.5*(common-difference)
                return r
            beta=np.linalg.lstsq(transform(X,-.5),transform(y,-.5),rcond=None)[0]
            residual=y-X@beta;wr=transform(residual,-.5);v=wr@wr/n
            obj=float(n*np.log(v)+n+np.log(plus).sum()+np.log(minus).sum())
            q=numbers(rows(path/"residuals.tsv"),"residualY")
            out.append({"trait":trait,"design":design,"fixed":fixed,"relationship":relation,"runtime":route,
                        "source_h2":h,"floor":1e-8,"analytic_ml_variance":float(v),"source_variance_minus_analytic":float(f["total_variance"])-v,
                        "source_minimum_minus_analytic":float(f["minimum"])-obj,"raw_residual_max_abs":diff(q,residual)["max_abs"]})
    (stage/"P219-SKIN-PROFILE.json").write_text(json.dumps({"rows":out},indent=2)+"\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("stage",type=Path)
    check(cli.parse_args().stage)
