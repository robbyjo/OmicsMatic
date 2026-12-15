"""Produce direct original results using the public BBKNN/Scanpy human pancreas example."""
import json
import sys
import warnings
from pathlib import Path

import anndata
import bbknn
from scipy.io import mmwrite

root=Path(sys.argv[1])
matrix=Path(sys.argv[2])
edition=sys.argv[3]
root.mkdir()
# AnnData resolves the original compound obs/obsm representation and category labels.
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    data=anndata.read_h5ad(matrix)
counts=data.obs["batch"].value_counts().to_dict()
samples=data.obs["sample"].astype(str).unique().tolist()
report={"edition":edition,"n_cells":data.n_obs,"input_features":data.n_vars,
        "stored_pcs":data.obsm["X_pca"].shape[1],"batch_sizes":{str(k):int(v) for k,v in counts.items()},
        "source_studies":samples,"graphs":{}}
for name,kwargs in [("default",{}),("exact",{"approx":False,"metric":"euclidean","use_faiss":False})]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bbknn.bbknn(data,batch_key="batch",use_rep="X_pca",**kwargs)
    out=root/name;out.mkdir()
    graph={}
    for key in ("distances","connectivities"):
        m=data.obsp[key]
        mmwrite(str(out/(key+".mtx")),m,precision=17,symmetry="general")
        graph[key+"_nnz"]=int(m.nnz)
    graph["parameters"]=data.uns["neighbors"]["params"]
    report["graphs"][name]=graph
(root/"reference.json").write_text(json.dumps(report,indent=2)+"\n")
