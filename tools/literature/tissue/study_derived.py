"""Replay original P009 pooling of held-out curves and observed Near/Far multiple-imputation tests."""
import argparse
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from tissue.main import conformalize_prediction_interval
from tissue.downstream import multiple_imputation_testing


def read(p):
    return pd.read_csv(p,sep="\t",index_col=0,float_precision="round_trip")


def run(stage):
    root=stage/"analysis/ventricle";obs=read(root/"measured.tsv.gz");meta=read(root/"meta.tsv")
    meta[["condition"]].to_csv(root/"conditions.tsv",index_label="cell_id",sep="\t")
    folds=json.loads((root/"folds.json").read_bytes()); key="input_predicted_expression"
    results=[];new=root/"direct";new.mkdir()
    with gzip.open(new/"held-intervals.tsv.gz","wt") as handle:
        for i,targets in enumerate(folds):
            d=root/("primary-"+str(i)+"-pc1");cal=(d/"calibration.txt").read_text().splitlines()
            a=ad.AnnData(X=obs.to_numpy(),dtype="float64");a.var_names=obs.columns;a.obs_names=obs.index
            p=read(d/"predicted.tsv.gz");a.obsm[key]=p
            for suffix,name in [("_score","scores"),("_error","residuals"),("_uncertainty","variability"),("_groups","groups")]:
                a.obsm[key+suffix]=read(d/(name+".tsv.gz"))
            v=a.obsm[key+"_uncertainty"]
            for alpha in (.05,.1,.2,.33,.5):
                conformalize_prediction_interval(a,key,cal,alpha_level=alpha,symmetric=False)
                lo=a.obsm[key+"_lo"];hi=a.obsm[key+"_hi"];df=pd.DataFrame(dict(cell=np.repeat(obs.index,len(targets)),
                    gene=np.tile(targets,len(obs)),fold=i,alpha=alpha,observed=obs[targets].to_numpy().ravel(),
                    predicted=p[targets].to_numpy().ravel(),uncertainty=v[targets].to_numpy().ravel(),
                    lower=lo[targets].to_numpy().ravel(),upper=hi[targets].to_numpy().ravel()))
                df.to_csv(handle,sep="\t",float_format="%.17g",na_rep="NA",index=False,header=(i==0 and alpha==.05))
                mask=(df.observed!=0)&(df.predicted!=0)&(df.uncertainty!=0);covered=(df.observed>df.lower)&(df.observed<df.upper)
                results.append(dict(fold=i,alpha=alpha,held_genes=len(targets),rows=len(df),eligible=int(mask.sum()),covered=int((covered&mask).sum()),coverage=float(covered[mask].mean())))
            if i==0:
                np.random.seed(444);state=np.random.get_state()
                (new/"pre-mi.json").write_text(json.dumps(dict(bit_generator=state[0],keys=state[1].tolist(),pos=state[2],has_gauss=state[3],cached_gaussian=state[4]))+"\n")
                a.obs["condition"]=meta["condition"]
                keys=multiple_imputation_testing(a,key,cal,"condition",test="ttest",n_imputations=100,group1="Near",group2="Far",symmetric=False,return_keys=True)
                pd.DataFrame({k:np.asarray(a.uns[k]).reshape(-1) for k in keys},index=p.columns).to_csv(new/"mi.tsv",sep="\t",index_label="gene",float_format="%.17g")
                # Inputs for TISSUE's native cross-fitted predictor, preserving predictor-before-calibrator semantics.
                (new/"targets.txt").write_text("\n".join(targets)+"\n")
                obs[cal].to_csv(new/"spatial-without-targets.tsv.gz",sep="\t",index_label="cell_id",float_format="%.17g")
    metrics=pd.DataFrame(results)
    pooled=[]
    for alpha,g in metrics.groupby("alpha"):
        pooled.append(dict(alpha=alpha,rows=int(g.rows.sum()),eligible=int(g.eligible.sum()),covered=int(g.covered.sum()),
                           pooled=float(g.covered.sum()/g.eligible.sum()),fold_weighted=float(np.average(g.coverage,weights=g.held_genes))))
    out=dict(status="PASS",folds=len(folds),genes=sum(map(len,folds)),cells=len(obs),coverage_by_alpha=pooled,
             eligibility="Measured expression, prediction and variability must be nonzero. Interval endpoints use strict inequalities. The authors combine fold coverages weighted by number of held-out genes.")
    (stage/"STUDY-INTERVALS.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
