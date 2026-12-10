#!/usr/bin/env python3
"""Compare original MAGIC 3.0.0 and the packaged bridge on the public release inputs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import warnings

import anndata as ad
import magic
import numpy as np
import pandas as pd
import scanpy
from scipy import sparse

SOURCE="f49a68f7d39d20149019dd7c03c3fd54d03ce20be079add9f765148822a454c9"
REFERENCE="ba281fb983147bada462e8185335d53236c6f3bbe1118fe499159fd3925e0831"


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()


def compare(x,y):
    if x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("shape or finiteness differs")
    difference=float(np.max(np.abs(x-y),initial=0))
    if not np.allclose(x,y,atol=2e-12,rtol=1e-12):
        raise ValueError(f"numeric difference {difference:g}")
    return difference


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","source-archive","work","receipt"):ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--java",default="java")
    args=ap.parse_args()
    jar=args.jar.resolve()
    work=args.work.resolve();work.mkdir(parents=True,exist_ok=False)
    if digest(args.source_archive)!=SOURCE:raise ValueError("source release checksum")
    import tarfile
    with tarfile.open(args.source_archive) as f:
        for n in ("test_data.csv","HMLE_TGFb_day_8_10.csv.gz"):
            m=next(x for x in f.getmembers() if x.name.endswith("/data/"+n))
            (work/n).write_bytes(f.extractfile(m).read())
    if digest(work/"HMLE_TGFb_day_8_10.csv.gz")!=REFERENCE:raise ValueError("HMLE reference")
    test=pd.read_csv(work/"test_data.csv")
    test.index=pd.Index([f"example_{k+1:04d}" for k in range(len(test))],name="cell")
    # Preserve source order. For a compact second dataset select the 160 most abundant
    # nonconstant features in the first 160 measured HMLE cells and normalize each
    # included cell by its library size across all original genes.
    raw=pd.read_csv(work/"HMLE_TGFb_day_8_10.csv.gz",nrows=160)
    varying=raw.columns[raw.max()!=raw.min()]
    keep=set(raw[varying].sum().nlargest(160).index)
    genes=[g for g in raw.columns if g in keep]
    measured=np.sqrt(raw[genes].div(raw.sum(axis=1).replace(0,np.nan),axis=0)*10000)
    measured.index=pd.Index([f"HMLE_{k+1:04d}" for k in range(len(raw))],name="cell")
    if measured.isna().any().any():raise ValueError("empty real library")
    for name,data in (("release",test),("hmle",measured)):
        data.to_csv(work/(name+".tsv"),sep="\t",float_format="%.17g")
    ann=ad.AnnData(X=sparse.csr_matrix(measured.to_numpy()),obs=pd.DataFrame(index=measured.index),
                   var=pd.DataFrame(index=measured.columns))
    ann.layers["half"]=ann.X*.5
    ann.write_h5ad(work/"hmle.h5ad")
    cases=[
        ("release-default","release",{},None),("hmle-graph","hmle",dict(n_pca=None,knn=7,knn_max=16,t=2),None),
        ("pca-exact","hmle",dict(n_pca=10,t=4),None),("pca-approximate","hmle",dict(n_pca=10,solver="approximate"),None),
        ("selected-approximate","hmle",dict(n_pca=10,solver="approximate",t=2),[genes[62],"absent_feature",genes[2]]),
        ("auto","hmle",dict(n_pca=None,t="auto"),None),("no-decay","hmle",dict(knn=6,n_pca=None,decay=None,t=1),None),
        ("sparse-h5ad-layer","h5ad",dict(knn=5,n_pca=12,t=2),[genes[130],genes[2]])]
    env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMBA_NUM_THREADS="1")
    base=[args.java,"-jar",str(jar),"magic","impute-original","--python",sys.executable]
    def call(name,cmd,expected=0):
        with (work/(name+".log")).open("w") as f:
            cp=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=1200)
        if cp.returncode!=expected: raise RuntimeError(f"{name} expected {expected}, returned {cp.returncode}")
    results={}
    for name,source,kwargs,selected in cases:
        dest=work/("packaged-"+name)
        if source=="h5ad":
            data=ad.AnnData(X=ann.layers["half"],obs=ann.obs.iloc[:,:0],var=ann.var.iloc[:,:0])
            cmd=[*base,"--h5ad",work/"hmle.h5ad","--layer","half"]
        else:
            data=pd.read_csv(work/(source+".tsv"),sep="\t",index_col=0,float_precision="round_trip").astype("float64")
            cmd=[*base,"--expression",work/(source+".tsv")]
        if selected:
            gene_file=work/(name+"-genes.txt");gene_file.write_text("\n".join(selected)+"\n");cmd+=["--genes",gene_file]
        for key,value in kwargs.items():
            cmd+=["--"+key.replace("_","-"),"none" if value is None else str(value)]
        np.random.seed(29)
        operator=magic.MAGIC(**kwargs,random_state=29,n_jobs=1,verbose=0)
        with warnings.catch_warnings(record=True) as direct_warnings:
            warnings.simplefilter("default"); direct=operator.fit_transform(data,genes=selected)
        call(name,[*cmd,"--seed","29","--export-graph","true","--out",dest])
        observed=pd.read_csv(dest/"imputed.tsv",sep="\t",index_col=0,float_precision="round_trip")
        m=direct.X if source=="h5ad" else direct.to_numpy()
        cols=list(direct.var_names if source=="h5ad" else direct.columns)
        ids=list(direct.obs_names if source=="h5ad" else direct.index)
        if list(observed.columns)!=cols or list(observed.index)!=ids:raise ValueError("source labels differ in "+name)
        graph=pd.read_csv(dest/"graph.tsv",sep="\t",float_precision="round_trip")
        row=pd.Index(ids).get_indexer(graph.cell);col=pd.Index(ids).get_indexer(graph.neighbor)
        if min(row.min(),col.min())<0 or graph.duplicated(["cell","neighbor"]).any():raise ValueError("bad graph labels")
        shape=(len(ids),len(ids))
        kval=sparse.csr_matrix((graph.affinity,(row,col)),shape=shape).toarray()
        pval=sparse.csr_matrix((graph.transition,(row,col)),shape=shape).toarray()
        dense=lambda v:v.toarray() if sparse.issparse(v) else np.asarray(v)
        result=dict(cells=len(ids),genes=len(cols),entries=int(observed.size),direct_expression_max_abs=compare(m,observed.to_numpy()),
                    directed_edges=len(graph),affinity_max_abs=compare(dense(operator.graph.K),kval),
                    transition_max_abs=compare(dense(operator.diff_op),pval),ordered_ids=True,source_warning_count=len(direct_warnings))
        if source=="h5ad":
            np.random.seed(29)
            wrapper=scanpy.external.pp.magic(data,name_list=selected,**kwargs,random_state=29,n_jobs=1,copy=True)
            if list(wrapper.var_names)!=cols:raise ValueError("Scanpy labels")
            result["scanpy_1_10_4_max_abs"]=compare(wrapper.X,observed.to_numpy())
        if name=="selected-approximate" and "missing from input data" not in (dest/"WARNINGS.md").read_text():
            raise ValueError("Missing gene warning")
        results[name]=result
    # Input and runtime boundaries. The original accepts explicit zero-valued genes;
    # the release default run above contains them naturally if present.
    (work/"dup.tsv").write_text("cell\tg\th\na\t1\t0\na\t2\t1\n")
    (work/"nonfinite.tsv").write_text("cell\tg\th\na\tNaN\t1\nb\t3\t0\n")
    (work/"absent.txt").write_text("unavailable_gene\n")
    failures={}
    for name,command,code,diagnostic in [
        ("duplicate-cells",[*base,"--expression",work/"dup.tsv"],2,"unique"),
        ("nonfinite",[*base,"--expression",work/"nonfinite.tsv"],2,"finite"),
        ("absent-genes",[*base,"--expression",work/"hmle.tsv","--genes",work/"absent.txt"],2,"None of the requested"),
        ("absent-layer",[*base,"--h5ad",work/"hmle.h5ad","--layer","absent"],2,"absent"),
        ("invalid-t",[*base,"--expression",work/"hmle.tsv","--t","0"],2,"t must be in"),
        ("no-python",[args.java,"-jar",jar,"magic","impute-original","--python",work/"absent-python","--expression",work/"hmle.tsv"],3,"runtime_install.py")]:
        dest=work/("boundary-"+name);call("negative-"+name,[*command,"--out",dest],code)
        if diagnostic not in (dest/"WARNINGS.md").read_text() or (dest/"imputed.tsv").exists():raise ValueError(name)
        failures[name]=dict(exit=code,diagnostic=True,partial_matrix=False)
    from importlib.metadata import version
    out=dict(status="PASS",source_release="3.0.0",jar_sha256=digest(jar),seed=29,
             direct_script_sha256=digest(Path(__file__)),python=sys.version.split()[0],
             package_versions={p:version(p) for p in ["magic-impute","graphtools","scprep","scanpy","pandas","numpy","scipy","scikit-learn"]},
             source_archive_sha256=SOURCE,public_hmle_sha256=REFERENCE,cases=results,boundaries=failures)
    args.receipt.write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
