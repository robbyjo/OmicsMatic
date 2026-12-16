"""Compare 3 residual definitions and inverse covariance to GenABEL and independent twin-block GLS.
Run genabel_native_controls.R first. Input files stay private; the output reports aggregate discrepancies.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import numpy as np
from scipy.optimize import minimize_scalar

CASES={"bmi-free":None,"height-free":None,"bmi-fixed":0.35,"bmi-zero":0.0,"bmi-one":1.0}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def asnum(v):
    return float("nan") if v in {"NA","NaN",""} else float(v)

def numeric(rows,column):
    return np.array([asnum(r[column]) for r in rows])

def groups(rows,k):
    # Source-order pairs may lose one or both observations through per-trait NA.
    ids=[r["id"] for r in rows]
    index={v:i for i,v in enumerate(ids)}
    a=np.ones(len(ids));partner=np.arange(len(ids));b=np.zeros(len(ids))
    for i,r in enumerate(rows):
        fam,tw=r["id"].split(".");j=index.get(fam+"."+("2" if tw=="1" else "1"))
        if j is None: continue
        related=2*float(k[ids[i]][ids[j]])
        assert related in {0.5,1.0}
        # A 2x2 twin additive block has eigenvalues 1 +/- related.
        high,low=1+related,max(1-related,1e-8)
        a[i]=(high+low)/2;b[i]=(high-low)/2;partner[i]=j
    return a,b,partner

def oracle(rows,k,trait,fixed):
    complete=[r for r in rows if r[trait]!="NA" and r["age"]!="NA"]
    a,b,partner=groups(complete,k)
    y=numeric(complete,trait)
    x=np.column_stack([np.ones(len(y)),numeric(complete,"age"),[float(r["sex"]=="M") for r in complete]])
    def weights(h,power):
        high=((1-h)+h*(a+b))**power
        low=((1-h)+h*(a-b))**power
        return (high+low)/2,(high-low)/2
    def multiply(v,diag,off):
        return diag*v+off*v[partner] if v.ndim==1 else diag[:,None]*v+off[:,None]*v[partner]
    def evaluate(h,start=False):
        diag,off=weights(h,-1)
        if start:
            beta=np.linalg.lstsq(x,y,rcond=None)[0]
        else:
            wx=multiply(x,diag,off)
            beta=np.linalg.solve(x.T@wx,wx.T@y)
        residual=y-x@beta
        quad=residual@multiply(residual,diag,off)
        v=float(np.var(residual,ddof=1) if start else max(quad/len(y),1e-6*np.var(y,ddof=1)))
        logdet=len(y)*np.log(v)+np.sum((np.log(1-h+h*(a+b))+np.log(1-h+h*(a-b)))/2)
        return float(logdet+quad/v),v,beta,residual,diag,off
    if fixed is None:
        lh=lambda h:evaluate(h)[0]
        optimum=minimize_scalar(lh,bounds=(1e-8,1-1e-8),method="bounded",options={"xatol":1e-12})
        assert optimum.success
        h=min([optimum.x,1e-8,1-1e-8],key=lh)
    else:h=fixed
    likelihood,v,beta,raw,diag,off=evaluate(h,start=h in (0,1))
    pg=(1-h)*multiply(raw,diag,off)
    white=multiply(raw,*weights(h,-0.5))
    fi=(1-(1-h)*np.mean(diag))/(h*v) if h else np.nan
    gr=white/np.sqrt(v*fi) if fi>0 else np.full(len(y),np.nan)
    inverse=np.diag(diag/v);index=np.arange(len(y));inverse[index,partner]+=off/v
    return dict(fit=np.array([len(y),h,v,v*h,v*(1-h),likelihood]),beta=beta,residualY=raw,
                pgresidualY=pg,grresidualY=gr,inverse=inverse)

def load_fit(p):
    fit=read(p/"fit.tsv");res=read(p/"residuals.tsv");effects=read(p/"fixed-effects.tsv");inv=read(p/"inverse.tsv")
    assert len(fit)==1 and [r["term"] for r in effects]==["(Intercept)","age","sexM"]
    ids=[r["id"] for r in res if r["measured"].lower()=="true"]
    assert ids==[r["id"] for r in inv] and ids==list(inv[0])[1:]
    measured=[r for r in res if r["measured"].lower()=="true"]
    for row in res:
        if row["measured"].lower()=="false": assert all(row[c]=="NA" for c in ("residualY","pgresidualY","grresidualY"))
    return dict(fit=np.array([asnum(fit[0][k]) for k in ("n","h2","total_variance","genetic_variance","environmental_variance","minimum")]),
                beta=numeric(effects,"estimate"),inverse=np.array([[asnum(r[i]) for i in ids] for r in inv]),
                **{c:numeric(measured,c) for c in ("residualY","pgresidualY","grresidualY")}),ids

def diff(a,b):
    assert a.shape==b.shape
    finite=np.isfinite(a)&np.isfinite(b)
    mx=float(np.max(np.abs(a[finite]-b[finite]))) if finite.any() else 0
    scale=max(1.0,float(np.max(np.abs(b[finite])))) if finite.any() else 1.0
    return dict(values=int(a.size),both_nonfinite=int(np.sum(~np.isfinite(a)&~np.isfinite(b))),
                disagree_finite=int(np.sum(np.isfinite(a)!=np.isfinite(b))),max_abs=mx,scaled=mx/scale,
                max_element_scaled=float(np.max(np.abs(a[finite]-b[finite])/np.maximum(1,np.abs(b[finite])))) if finite.any() else 0.0)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("jar","work","source-data","result"):p.add_argument("--"+opt,required=True,type=Path)
    a=p.parse_args(); rows=read(a.work/"phenotypes.tsv");k={v["id"]:v for v in read(a.work/"kinship.tsv")}
    result={"source":"OpenMx::twinData","source_commit":"a5510262fc03d20607c32b04a3a84d9623bcad59",
            "source_sha256":sha(a.source_data),"family_source_rows":3808,"selected_pairs":128,
            "selected_people":256,"jar_sha256":sha(a.jar),"verifier_sha256":sha(Path(__file__)),
            "original_driver_sha256":sha(Path(__file__).with_suffix(".R")),"cases":{}}
    assert result["source_sha256"]=="30fd956b1614e62ace5d64b79b5e0142a2bfe9cf3ce404d166d199f3e4c466ac"
    for case,h in CASES.items():
        trait=case.split("-")[0];target=a.work/(case+"-native")
        cmd=["java","-jar",a.jar,"genabel","polygenic","--phenotypes",a.work/"phenotypes.tsv","--trait",trait,"--covariates","age,sex",
             "--kinship",a.work/"kinship.tsv","--write-inverse","true","--out",target,"--no-log","--no-config"]
        if h is not None:cmd+=["--fix-h2",str(h)]
        subprocess.run(cmd,check=True)
        native,ids=load_fit(target);stock,stock_ids=load_fit(a.work/case);ind=oracle(rows,k,trait,h)
        assert ids==stock_ids==[r["id"] for r in rows if r[trait]!="NA" and r["age"]!="NA"]
        comp={provider:{c:diff(native[c],obj[c]) for c in native} for provider,obj in (("original",stock),("independent",ind))}
        result["cases"][case]={"measured":len(ids),"native_fit":native["fit"].tolist(),"original_fit":stock["fit"].tolist(),
                               "comparison":comp,"original_status":(a.work/case/"original-warnings.txt").read_text().splitlines()}
        for name,m in comp["independent"].items():
            assert m["disagree_finite"]==0 and m["max_element_scaled"]<2e-6,(case,name,m)
        for name,m in comp["original"].items():
            if case=="bmi-zero" and name=="grresidualY":continue
            assert m["disagree_finite"]==0 and m["max_element_scaled"]<2e-4,(case,name,m)
    a.result.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")

if __name__=="__main__":main()
