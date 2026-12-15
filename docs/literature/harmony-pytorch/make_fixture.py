# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate a deterministic cell-embedding fixture and run the genuine Harmony-PyTorch function."""
import argparse
import json
from pathlib import Path
from importlib.metadata import version

import numpy as np
import pandas as pd


def inputs():
    rng=np.random.default_rng(4731)
    n=210
    row=np.arange(n)
    donor=np.array(["B","T","A","K","Z"])[row%5]
    technical=np.array(["r2","r1","r3"])[(row//5)%3]
    cell_type=(row*17)%4
    X=(rng.normal(size=(n,7))*0.17+rng.normal(size=(5,7))[row%5]*0.45+rng.normal(size=(4,7))[cell_type]).astype("float32")
    cells=pd.Index(["synthetic_%03d" % i for i in row],name="cell")
    obs=pd.DataFrame({"donor":donor,"technical":technical},index=cells)
    return pd.DataFrame(X,index=cells,columns=["dim%d" % (i+1) for i in range(X.shape[1])]),obs


def write_inputs(folder):
    import anndata as ad
    frame,obs=inputs()
    frame.astype("float64").to_csv(folder/"embedding.tsv",sep="\t")
    extra=pd.DataFrame({"donor":["unused"],"technical":["control"]},index=pd.Index(["metadata_only"],name="cell"))
    pd.concat([obs,extra]).sample(frac=1,random_state=45).to_csv(folder/"metadata.tsv",sep="\t")
    obj=ad.AnnData(obs=obs,shape=(len(obs),0),obsm={"X_pca":frame.to_numpy()})
    obj.write_h5ad(folder/"embedding.h5ad")


CASES = {
    "default": (["donor"],{}),
    "joint": (["donor","technical"],{"n_clusters":5,"theta":1.3,"tau":3,"sigma":0.18,"random_state":9,"block_proportion":0.13}),
    "original-ridge": (["donor","technical"],{"n_clusters":4,"correction_method":"original","ridge_lambda":0.7,"max_iter_harmony":3,
                     "max_iter_clustering":7,"tol_harmony":0.000002,"tol_clustering":0.00004,"random_state":14}),
    "one-cluster": (["donor"],{"n_clusters":1,"max_iter_harmony":2,"max_iter_clustering":4}),
}


def run_reference(folder,case):
    from harmony import harmonize
    frame,obs=inputs()
    keys,kw=CASES[case]
    corrected=harmonize(frame.to_numpy(),obs,batch_key=keys[0] if len(keys)==1 else keys,n_jobs=1,**kw)
    out=pd.DataFrame(corrected.astype("float64"),index=frame.index,columns=frame.columns)
    out.to_csv(folder/"direct.tsv",sep="\t")
    (folder/"direct.json").write_text(json.dumps({"edition":version("harmony-pytorch"),"case":case,"batch_columns":keys,"options":kw},indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--case",choices=list(CASES))
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    if args.case:run_reference(args.out,args.case)
    else:write_inputs(args.out)
