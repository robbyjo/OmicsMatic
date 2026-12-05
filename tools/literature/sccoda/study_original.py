"""Fit the original published software to a private directory of public donor composition counts."""
import argparse
import json
import os
from pathlib import Path
import random

for key,value in {"CUDA_VISIBLE_DEVICES":"-1","TF_ENABLE_ONEDNN_OPTS":"0","TF_NUM_INTRAOP_THREADS":"1",
                  "TF_NUM_INTEROP_THREADS":"1","OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
                  "TF_CPP_MIN_LOG_LEVEL":"2"}.items():
    os.environ[key]=value

import numpy as np
import pandas as pd
import tensorflow as tf
from anndata import AnnData
from sccoda.util.comp_ana import CompositionalAnalysis


def fit(inputs, dest, baseline, seed, draws, burnin):
    dest.mkdir(mode=0o700)
    counts=pd.read_csv(inputs/"counts.tsv",sep="\t",index_col="sample_id")
    obs=pd.read_csv(inputs/"covariates.tsv",sep="\t",index_col="sample_id")
    if not counts.index.equals(obs.index) or not obs.index.is_unique or counts.isna().any().any():
        raise ValueError("Sample axes do not match")
    groups=sorted(set(obs.Condition)-{baseline})
    if not groups or baseline not in set(obs.Condition):
        raise ValueError("Baseline missing")
    obs["Condition"]=pd.Categorical(obs.Condition,categories=[baseline,*groups])
    data=AnnData(X=counts.to_numpy(dtype=np.float64),obs=obs,var=pd.DataFrame(index=counts.columns),dtype=np.float64)
    random.seed(seed); np.random.seed(seed); tf.random.set_seed(seed)
    model=CompositionalAnalysis(data,formula="Condition",reference_cell_type="automatic",automatic_reference_absence_threshold=.05)
    result=model.sample_hmc(num_results=draws,num_burnin=burnin,num_leapfrog_steps=10,step_size=.01,verbose=False)
    ref_index=int(result.model_specs["reference"])
    for fdr in (.05,.001):
        result.set_fdr(est_fdr=fdr)
        suffix="" if fdr==.05 else "-fdr001"
        result.effect_df.to_csv(dest/("effects"+suffix+".tsv"),sep="\t")
        result.intercept_df.to_csv(dest/("intercepts"+suffix+".tsv"),sep="\t")
        result.credible_effects().to_csv(dest/("credible"+suffix+".tsv"),sep="\t")
    meta={"release":"0.1.9","seed":seed,"draws":draws,"burnin":burnin,"reference":counts.columns[ref_index],
          "reference_index":ref_index,"levels":[baseline,*groups],"cell_types":list(counts.columns),
          "retained_draws":int(result.posterior.sizes["draw"]),"chain_count":int(result.posterior.sizes["chain"]),
          "acceptance_rate":float(result.sampling_stats["acc_rate"])}
    (dest/"study-run.json").write_text(json.dumps(meta,indent=2)+"\n")
    # Historical ArviZ applies the numeric compression filter to variable-length string coordinates.
    # An uncompressed NetCDF carries the identical posterior variables and labels.
    temp=dest/"posterior.partial.nc"
    result.to_netcdf(str(temp),compress=False)
    import arviz as az
    restored=az.from_netcdf(str(temp))
    if not restored.posterior.equals(result.posterior) or not restored.sample_stats.equals(result.sample_stats):
        raise ValueError("Persisted posterior or sampling diagnostics differ on full readback")
    temp.replace(dest/"posterior.nc")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("new_output",type=Path)
    p.add_argument("--baseline",required=True)
    p.add_argument("--seed",type=int,default=117)
    p.add_argument("--draws",type=int,default=20000)
    p.add_argument("--burnin",type=int,default=5000)
    a=p.parse_args()
    fit(a.inputs,a.new_output,a.baseline,a.seed,a.draws,a.burnin)
