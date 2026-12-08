"""Reconstruct P009 mouse clock expression for the complete released T-cell and OPC populations."""
import argparse
import ast
from pathlib import Path
import json
import pickle
import sys
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import normalize


def code(path,names):
    tree=ast.parse(path.read_text());body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert len(body)==len(names)
    program="from __future__ import annotations\n"+"\n".join(ast.unparse(n) for n in body)
    ns=dict(np=np,NearestNeighbors=NearestNeighbors,csr_matrix=csr_matrix)
    exec(compile(program,str(path),"exec"),ns)
    return ns


class Clock(pickle.Unpickler):
    allowed={("sklearn.pipeline","Pipeline"),("sklearn.preprocessing._data","StandardScaler"),
             ("sklearn.linear_model._coordinate_descent","LassoCV"),("numpy","dtype"),("numpy.core.numeric","_frombuffer"),
             ("numpy.core.multiarray","scalar")}
    def find_class(self,m,n):
        if (m,n) not in self.allowed:raise ValueError(f"Unexpected serialized constructor {m}.{n}")
        return super().find_class(m,n)


def model(stage,cell):
    fn=next((stage/"refs/pkg/spatialclock/clocks").glob("*_"+cell+".pkl"))
    with fn.open("rb") as f:return Clock(f).load()


def read(p,ref):
    with h5py.File(p) as f:
        def col(k):
            return f[k].asstr()[:] if f[k].dtype.kind in "OSU" else f[k][:]
        return dict(X=f["X"][:],genes=col("genes").tolist(),meta=pd.DataFrame({k:col(k) for k in (["source_row","age","mouse_id","volume"] if ref else ["source_row","age","donor_id"])}),xy=f["spatial"][:])


def smooth(coords,groups,X,stage):
    graph=code(stage/"refs/squidpy-1.2.3-build.py",["_build_connectivity"])["_build_connectivity"]
    prop=code(stage/"refs/source/spatial_propagation.py",["propagate","update"])["propagate"]
    out=X.copy()
    for group in pd.unique(groups):
        ids=np.flatnonzero(groups==group);n=len(ids)
        if n==1:continue
        adj=graph(coords[ids],n_neighs=min(20,n-1),set_diag=True)
        out[ids]=prop(X[ids],normalize(adj,norm="l1",axis=1),.8,max_iter=30,tol=.01,verbose=False)
    return out


def tab(df,path):
    df.index.name="cell_id";df.to_csv(path,sep="\t",float_format="%.17g")


def prepare(stage,slug):
    cell=slug.replace("-"," ");out=stage/"analysis"/slug;out.mkdir(exist_ok=True)
    ref=read(stage/"data"/("P009-coronal-"+slug+".h5"),True)
    rows=ref["meta"];genes=ref["genes"];x=ref["X"]/rows["volume"].to_numpy()[:,None]
    x=np.log1p(x*(250/x.sum(axis=1))[:,None])
    smoothed=smooth(ref["xy"],rows.mouse_id.to_numpy(),x,stage)
    means=pd.read_csv(next((stage/"refs/pkg/spatialclock/clocks/mean_impute_files").glob("*_"+cell+".csv")))
    assert list(means)==genes
    mod=model(stage,cell)
    baseline=np.abs(smoothed.mean(axis=0)-means.iloc[0].to_numpy(float))
    archive_means=np.abs(means.iloc[0].to_numpy(float)-mod[0].mean_)
    pbs=[]
    for mouse in sorted(pd.unique(rows.mouse_id)):
        ix=np.flatnonzero(rows.mouse_id.to_numpy()==mouse)
        np.random.seed(444)
        seeds=np.random.randint(0,10**6,100)
        for s in seeds:
            np.random.seed(s)
            sampled=np.random.choice(np.arange(len(ix)),20)
            pbs.append(smoothed[ix[sampled]].mean(axis=0))
    state=np.random.get_state()
    (out/"rng-state.json").write_text(json.dumps(dict(bit_generator=state[0],keys=state[1].tolist(),pos=state[2],has_gauss=state[3],cached_gaussian=state[4])))
    pdref=pd.DataFrame(np.array(pbs),columns=genes,index=["pb"+str(i+1) for i in range(len(pbs))])
    tab(pdref,out/"reference.tsv.gz")
    qs=[];allmeta=[]
    for cohort in ["AGING","LPS"]:
        q=read(stage/"data"/("Allen-"+cohort+"-"+slug+".h5"),False)
        shared=np.intersect1d(genes,q["genes"]).tolist()
        idx=[q["genes"].index(s) for s in shared]
        # Colors/plots require source cohort metadata. Donor IDs are paired with cohort explicitly.
        qmeta=q["meta"];names=[cohort+"-"+str(i) for i in qmeta.source_row]
        qmeta.index=names;qmeta["cohort"]=cohort
        mat=smooth(q["xy"],qmeta.donor_id.to_numpy(),q["X"][:,idx],stage)
        qs.append(pd.DataFrame(mat,index=names,columns=shared));allmeta.append(qmeta)
    assert list(qs[0])==list(qs[1]);query=pd.concat(qs);tab(query,out/"spatial.tsv.gz");tab(pd.concat(allmeta),out/"cell-metadata.tsv")
    missing=[g for g in genes if g not in query]
    for dest,values in [("genes.txt",missing),("clock-genes.txt",genes),("held-out.txt",[shared[i] for i in (0,len(shared)//2,-1)])]:
        (out/dest).write_text("\n".join(values)+"\n")
    constants=[g for g in shared if query[g].nunique()==1 or pdref[g].nunique()==1]
    z=dict(cell_type=cell,reference_mice=int(rows.mouse_id.nunique()),reference_cells=len(rows),reference_pseudocells=len(pdref),query_cells=len(query),
           query_cohorts={m:len(q) for m,q in zip(("AGING","LPS"),qs)},observed_genes=len(shared),missing_genes=len(missing),shared_constant_genes=constants,
           negative_measured=int((query.to_numpy()<0).sum()),reconstructed_vs_deposited_gene_mean_max_abs=float(baseline.max()),
           reconstructed_vs_deposited_gene_mean_rmse=float(np.sqrt(np.mean(baseline**2))),deposited_vs_fitted_scaler_gene_mean_max_abs=float(archive_means.max()),
           rng_state_file="rng-state.json",sampling_rule="Reseed 444 per mouse. Draw 100 seeds and resample 20 cells with replacement per seed, retaining the post-last-draw state.")
    (out/"preparation.json").write_text(json.dumps(z,indent=2)+"\n")
    return z


def restore_state(p):
    r=json.loads(p.read_bytes());np.random.set_state((r["bit_generator"],np.array(r["keys"],dtype="uint32"),r["pos"],r["has_gauss"],r["cached_gaussian"]))


def direct(stage,slug):
    out=stage/"analysis"/slug
    sys.path.insert(0,str(stage/"refs/source"));from SpaGE.main import SpaGE
    ref=pd.read_csv(out/"reference.tsv.gz",sep="\t",index_col=0,float_precision="round_trip")
    qry=pd.read_csv(out/"spatial.tsv.gz",sep="\t",index_col=0,float_precision="round_trip")
    genes=(out/"genes.txt").read_text().splitlines()
    restore_state(out/"rng-state.json")
    pred=SpaGE(qry,ref,15,genes_to_predict=genes);pred.index=qry.index
    tab(pred,out/"direct-predictions.tsv.gz")
    joint=pd.concat([qry,pred],axis=1)[list(ref)].clip(lower=0)
    tab(joint,out/"direct-assembled.tsv.gz")
    mod=model(stage,slug.replace("-"," "));ages=mod[1].predict(joint.to_numpy().astype(np.float64))
    m=pd.read_csv(out/"cell-metadata.tsv",sep="\t",index_col=0)
    m["prediction_months"]=ages;tab(m,out/"direct-ages.tsv")
    return pred


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",type=Path);ap.add_argument("op",choices=["prepare","direct"]);ap.add_argument("slug",choices=["OPC","T-cell"]);a=ap.parse_args()
    (prepare if a.op=="prepare" else direct)(a.stage.resolve(),a.slug)
