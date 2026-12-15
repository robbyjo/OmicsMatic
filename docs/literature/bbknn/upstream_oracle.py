"""Direct original BBKNN and Scanpy-AnnData controls on constructed human-style embeddings."""
import csv
import hashlib
import inspect
import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import bbknn
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

CASES = {
    "default":{}, "annoy-k1":{"neighbors_within_batch":1}, "annoy-euclidean":{"metric":"euclidean"},
    "euclidean":{"approx":False,"metric":"euclidean","neighbors_within_batch":2,"use_faiss":False},
    "euclidean-k1":{"approx":False,"metric":"euclidean","neighbors_within_batch":1,"use_faiss":False},
    "l2-k1":{"approx":False,"metric":"l2","neighbors_within_batch":1,"use_faiss":False},
    "l2":{"approx":False,"metric":"l2","neighbors_within_batch":2},
    "manhattan":{"approx":False,"metric":"manhattan","neighbors_within_batch":2},
    "manhattan-k1":{"approx":False,"metric":"manhattan","neighbors_within_batch":1},
    "chebyshev":{"approx":False,"metric":"chebyshev","neighbors_within_batch":2},
    "chebyshev-k1":{"approx":False,"metric":"chebyshev","neighbors_within_batch":1},
    "trim1":{"approx":False,"metric":"l2","neighbors_within_batch":2,"trim":1},
    "trim2":{"approx":False,"metric":"l2","neighbors_within_batch":2,"trim":2},
    "no-trim":{"approx":False,"metric":"l2","neighbors_within_batch":2,"trim":0},
    "mix0":{"approx":False,"metric":"l2","neighbors_within_batch":2,"set_op_mix_ratio":0.},
    "mixhalf":{"approx":False,"metric":"l2","neighbors_within_batch":2,"set_op_mix_ratio":0.5},
    "localhalf":{"approx":False,"metric":"l2","neighbors_within_batch":2,"local_connectivity":0.5},
    "local15":{"approx":False,"metric":"l2","neighbors_within_batch":2,"local_connectivity":1.5},
    "one-pc":{"approx":False,"metric":"l2","neighbors_within_batch":2,"n_pcs":1},
    "ties":{"approx":False,"metric":"l2","neighbors_within_batch":2,"trim":1},
    "pynd":{"approx":True,"use_annoy":False,"pynndescent_n_neighbors":10,"pynndescent_random_state":91},
    "unsupported-metric":{"metric":"missing-metric"},
    "small-batch":{"neighbors_within_batch":99},
}


def write_counts(path,matrix):
    mmwrite(str(path),matrix,symmetry="general",precision=17)


def fixture(root):
    rng=np.random.RandomState(81473)
    data=rng.normal(size=(45,5))*np.array([1.,2.3,.82,1.97,.45])+np.array([.6,-.4,.3,1.1,1.2])
    batch=np.array(["B","C","A"]*15)
    cells=["NA","001"]+["cell_"+str(j) for j in range(2,len(batch))]
    pd.DataFrame(data,index=cells,columns=["PC"+str(i) for i in range(1,6)]).to_csv(
        root/"embedding.tsv",sep="\t",index_label="cell",float_format="%.17g")
    obs=pd.DataFrame({"batch":pd.Categorical(batch)},index=pd.Index(cells,name="cell"))
    obs.iloc[::-1].to_csv(root/"metadata.tsv",sep="\t")
    return data,obs


def main():
    root=Path(sys.argv[1]);edition=sys.argv[2];root.mkdir()
    values,obs=fixture(root)
    a=ad.AnnData(sparse.csr_matrix((len(obs),2),dtype=np.float32),obs=obs.copy())
    a.obsm["X_pca"]=values.copy()
    a.write_h5ad(root/"embedding.h5ad")
    results={}
    for name,kwargs in CASES.items():
        if name=="pynd" and edition=="1.4.1":continue
        dest=root/name;dest.mkdir()
        pca=values.copy()
        if name=="ties":pca[:3,:]=pca[0];pca[5]=pca[3]
        a.obsm["X_pca"]=pca
        if name=="ties":
            pd.DataFrame(pca,index=obs.index,columns=["PC"+str(i) for i in range(1,6)]).to_csv(
                dest/"embedding.tsv",sep="\t",index_label="cell",float_format="%.17g")
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                bbknn.bbknn(a,batch_key="batch",use_rep="X_pca",**kwargs)
            params=a.uns["neighbors"]["params"];dist=a.obsp["distances"];conn=a.obsp["connectivities"]
            write_counts(dest/"distances.mtx",dist);write_counts(dest/"connectivities.mtx",conn)
            results[name]={"status":"success","params":params,"distances_nnz":int(dist.nnz),"connectivities_nnz":int(conn.nnz)}
            # The internal rank arrays are a separate original control; the public return contains the two sparse graphs.
            if params["bbknn"]["computation"] in ("cKDTree","KDTree"):
                if edition=="1.4.1":
                    distances,idx=bbknn.get_graph(pca,obs.batch.values,kwargs.get("neighbors_within_batch",3),
                         kwargs.get("n_pcs",50),False,params["metric"],False,10)
                else:
                    from bbknn import matrix
                    raw=dict(neighbors_within_batch=kwargs.get("neighbors_within_batch",3),
                             n_pcs=kwargs.get("n_pcs",50),metric=params["metric"],computation=params["bbknn"]["computation"])
                    distances,idx=matrix.get_graph(pca,obs.batch.values,raw)
                sort=np.argsort(distances,axis=1)
                np.savetxt(dest/"neighbors.tsv",np.take_along_axis(idx,sort,axis=1),fmt="%d",delimiter="\t")
                np.savetxt(dest/"neighbor-distances.tsv",np.take_along_axis(distances,sort,axis=1),fmt="%.17g",delimiter="\t")
        except Exception as err:
            results[name]={"status":"error","type":type(err).__name__,"message":" ".join(str(err).split())}
    (root/"results.json").write_text(json.dumps(results,indent=2,default=lambda x:x.item())+"\n")


if __name__=="__main__":
    main()
