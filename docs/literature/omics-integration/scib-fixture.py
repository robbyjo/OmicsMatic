"""Create numerical references on synthetic donor-labelled matrices and human IDs."""
from pathlib import Path
import subprocess
import anndata
import numpy as np
import pandas as pd
import scanpy as sc
import scib
from scipy import sparse

assert scib.__version__=="1.1.4"
rng = np.random.default_rng(75)
n = 240
donor = np.repeat(np.arange(4),60)
group = np.tile(np.arange(3),80)
meta = pd.DataFrame({"donorID_unified":pd.Categorical(["d%d"%d for d in donor]),
                     "level_3_annot":pd.Categorical(["t%d"%g for g in group])},
                     index=["cell%d"%i for i in range(n)])
rate = np.exp(rng.normal(0,.7,size=(3,120))[group] + rng.normal(0,.55,size=(4,120))[donor])
x = sparse.csr_matrix(np.log1p(rng.poisson(rate)).astype(np.float32))
pre = anndata.AnnData(x,obs=meta)
post = pre.copy()
post.obsm["corrected"] = rng.normal(size=(n,12)) + rng.normal(0,.9,(3,12))[group] + rng.normal(0,.2,(4,12))[donor]
sc.pp.neighbors(post,use_rep="corrected",n_neighbors=15,random_state=41)
pre.write_h5ad("before.h5ad")
post.write_h5ad("after.h5ad")
wrong=post[::-1].copy()
wrong.write_h5ad("wrong.h5ad")
s = scib.metrics.metrics_fast(pre,post,batch_key="donorID_unified",label_key="level_3_annot",
                              embed="corrected",organism="human",verbose=False)
s.dropna().to_csv("metrics.ref",sep="\t",index_label="metric",header=["value"])
print(s.dropna())
