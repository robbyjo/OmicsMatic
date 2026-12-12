"""Compare the packaged native and original PLS commands with a direct release-specific estimator."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import warnings

for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[var]="1"

import numpy as np
import sklearn
from sklearn.cross_decomposition import PLSRegression


def write(path,labels,features,values):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"wt",encoding="utf8",newline="") as f:
        # Input TSV preserves quotes literally in identifiers, as documented for project matrix inputs.
        f.write("sample\t"+"\t".join(features)+"\n")
        for label,row in zip(labels,values):
            f.write(label+"\t"+"\t".join(repr(float(v)) for v in row)+"\n")


def read(file):
    with file.open(encoding="utf8",newline="") as f:
        r=csv.reader(f,delimiter="\t")
        header=next(r)
        rows=list(r)
    return header[1:],[row[0] for row in rows],np.array([row[1:] for row in rows],dtype=float).reshape(len(rows),len(header)-1)


def expected(model,xnew,ids,features,targets,held):
    axes=[f"PLS{i+1}" for i in range(model.n_components)]
    out={}
    for side,labels in [("x",features),("y",targets)]:
        out[side+"-scores"]=axes,ids,getattr(model,side+"_scores_")
        for field in ("weights","loadings","rotations"):
            out[side+"-"+field]=axes,labels,getattr(model,side+"_"+field+"_")
        out[side+"-scaling"]=["mean","scale"],labels,np.column_stack([getattr(model,"_"+side+"_mean"),getattr(model,"_"+side+"_std")])
    out["coefficients"]=features,targets,model.coef_
    out["prediction-scores"]=axes,held,model.transform(xnew)
    out["predictions"]=targets,held,model.predict(xnew).reshape(len(held),len(targets))
    sums=np.array([np.linalg.norm(np.outer(t,q),"fro")**2 for t,q in zip(model.x_scores_.T,model.y_loadings_.T)])
    vip=np.full(len(features),np.nan)
    if sums.sum()>0:
        squared=np.zeros(len(features))
        for h in range(len(model.n_iter_)):
            w=model.x_weights_[:,h]
            squared+=sums[h]*(w/np.linalg.norm(w))**2
        vip=np.sqrt(len(features)*squared/sums.sum())
    out["vip"]=["VIP"],features,vip[:,None]
    out["iterations"]=["iterations"],axes[:len(model.n_iter_)],np.asarray(model.n_iter_)[:,None]
    return out


def run(args,case,release):
    rng=np.random.RandomState(7304)
    n,p,q=33,9,3
    ids=["01","NA",'quoted"id']+[f"s{i}" for i in range(3,n)]
    features=[f"feature{i}" for i in range(p)]
    targets=[f"out{i}" for i in range(q)]
    held=["held1","other","new3","new4"]
    x=rng.normal(size=(n,p))*np.linspace(0.2,5,p)+np.arange(p)*2.7
    new=rng.normal(size=(len(held),p))*np.linspace(0.2,5,p)+np.arange(p)*2.7
    a=rng.normal(size=(p,q));y=x@a+rng.normal(size=(n,q))*.3
    y*=np.array([1.,2.,7.])
    scale=case!="unscaled"
    limit=1 if case=="maxiter" else 500
    k=4
    if case=="single":y=y[:,:1];targets=targets[:1]
    if case=="constant-y":y[:]=[1.,2.,3.]
    if case=="collinear":
        x[:,2]=x[:,3]*3-2;new[:,2]=new[:,3]*3-2
        x[:,0]=1;new[:,0]=4
    stage=args.output/case
    stage.mkdir(parents=True)
    write(stage/"x.tsv.gz",ids,features,x)
    perm=rng.permutation(n)
    write(stage/"y.tsv",[ids[i] for i in perm],targets,y[perm])
    perm=rng.permutation(p)
    write(stage/"new.tsv",held,[features[i] for i in perm],new[:,perm])
    model=PLSRegression(n_components=k,scale=scale,max_iter=limit,tol=1e-6)
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        model.fit(x,y)
        ref=expected(model,new,ids,features,targets,held)
    result=dict(iterations=list(model.n_iter_),original_warnings=[str(w.message) for w in captured],engines={})
    for engine in ("original","java"):
        dest=stage/engine
        cmd=["java","-XX:ActiveProcessorCount=2","-Xmx1g","-jar",str(args.jar),"sklearn","pls",
             "--matrix",str(stage/"x.tsv.gz"),"--response",str(stage/"y.tsv"),"--predict",str(stage/"new.tsv"),
             "--components",str(k),"--reference-version",release,"--scale",str(scale).lower(),
             "--max-iterations",str(limit),"--tolerance","1e-6","--out",str(dest),"--no-config","--no-log"]
        if engine=="original":cmd+=["--python",sys.executable]
        proc=subprocess.run(cmd,capture_output=True,text=True)
        if proc.returncode:raise ValueError(f"{engine} failed for {case} with {proc.returncode}: {proc.stderr[-500:]}")
        proof={}
        for file,(cols,rows,target) in ref.items():
            names,labs,observed=read(dest/(file+".tsv"))
            assert names==cols and labs==rows,(file,engine)
            tolerance=1e-9 if engine=="java" else 1e-12
            np.testing.assert_allclose(observed,target,rtol=tolerance,atol=tolerance,equal_nan=True,err_msg=engine+" "+case+" "+file)
            finite=np.isfinite(target)
            proof[file]=dict(values=int(observed.size),max_abs_difference=float(np.max(np.abs(observed[finite]-target[finite]),initial=0)))
        result["engines"][engine]=dict(tables=proof,warning=(dest/"WARNINGS.md").is_file())
        if case in ("constant-y","maxiter"):assert result["engines"][engine]["warning"]
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    release=sklearn.__version__
    assert release in ("1.3.0","1.3.2","1.7.1")
    result={case:run(args,case,release) for case in ("multi","unscaled","single","maxiter","constant-y","collinear")}
    summary=dict(version=release,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),cases=result)
    (args.output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8")
