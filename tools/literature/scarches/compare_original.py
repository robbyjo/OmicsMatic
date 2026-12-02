"""Compare the packaged Java command with the ArchMap-cited scArches source on Scanpy's PBMC fixture."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import urllib.request

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
import sklearn

COMMIT = "66deab332e60407ac70f84375ab849b08a5dfab9"
SOURCE_HASH = "e8e13ace74a913179f30e6afc8bb2a722bfe9f52af44aa30e9fe0143513c5d2c"
SOURCE = f"https://raw.githubusercontent.com/theislab/scarches/{COMMIT}/scarches/utils/knn.py"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare(java, jar, work):
    work.mkdir()
    source = work / "knn.py"
    source.write_bytes(urllib.request.urlopen(SOURCE, timeout=60).read())
    if sha(source) != SOURCE_HASH:
        raise ValueError("scArches source hash differs")
    spec = importlib.util.spec_from_file_location("scarches_original_knn", source)
    upstream = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(upstream)

    dataset = Path(sc.__file__).parent / "datasets/10x_pbmc68k_reduced.h5ad"
    data = sc.datasets.pbmc68k_reduced()
    # Promote the exact stored float32 coordinates to float64 on both sides.
    latent = data.obsm["X_pca"].astype(np.float64)
    annotations = data.obs[["bulk_labels", "phase", "louvain"]].copy()
    annotations.columns = ["label_" + c for c in annotations.columns]
    is_query = np.arange(data.n_obs) % 5 == 0
    ref = anndata.AnnData(latent[~is_query], dtype=latent.dtype, obs=annotations.loc[~is_query].copy())
    query = anndata.AnnData(latent[is_query], dtype=latent.dtype, obs=annotations.loc[is_query].copy())
    for name, adata in [("reference",ref),("query",query)]:
        coords = pd.DataFrame(adata.X, index=adata.obs_names, columns=[f"PC{i+1}" for i in range(adata.n_vars)])
        coords.to_csv(work / (name+".tsv"), sep="\t", index_label="cell", float_format="%.17g")
    ref.obs.iloc[::-1].to_csv(work/"labels.tsv", sep="\t", index_label="cell")
    runs = []
    for k, cutoff in [(15,None),(50,0.65)]:
        model = upstream.weighted_knn_trainer(ref,"X",n_neighbors=k)
        expected, uncertainty, indices = upstream.weighted_knn_transfer(
            query,"X",ref.obs,"label_",model,threshold=cutoff if cutoff is not None else 1,
            pred_unknown=cutoff is not None)
        distances, ordered = model.kneighbors(query.X)
        np.testing.assert_array_equal(indices,ordered)
        out = work / f"java-k{k}"
        command = [str(java),"-jar",str(jar),"scarches-transfer","--reference",str(work/"reference.tsv"),
                   "--query",str(work/"query.tsv"),"--labels",str(work/"labels.tsv"),"--label-prefix","label_",
                   "--neighbors",str(k),"--out",str(out),"--no-config"]
        if cutoff is not None:
            command += ["--min-probability",str(cutoff)]
        subprocess.run(command,check=True)
        calls = pd.read_csv(out/"predictions.tsv",sep="\t",dtype={"cell":str,"label":str},keep_default_na=False)
        neighbors = pd.read_csv(out/"neighbors.tsv",sep="\t",dtype={"cell":str,"reference_cell":str})
        np.testing.assert_array_equal(neighbors.cell.to_numpy(),np.repeat(query.obs_names,k))
        np.testing.assert_array_equal(neighbors["rank"].to_numpy(),np.tile(np.arange(1,k+1),query.n_obs))
        np.testing.assert_array_equal(neighbors.reference_cell.to_numpy().reshape(indices.shape),ref.obs_names.to_numpy()[indices])
        d_error = float(np.max(np.abs(neighbors.distance.to_numpy().reshape(indices.shape)-distances)))
        errors = []
        for col in expected.columns:
            chosen = calls[calls.annotation==col]
            np.testing.assert_array_equal(chosen.cell.to_numpy(),query.obs_names)
            np.testing.assert_array_equal(chosen.label.to_numpy(),expected[col].to_numpy())
            errors.extend(abs(chosen.uncertainty.to_numpy()-uncertainty[col].astype(float).to_numpy()))
        assert len(calls)==query.n_obs*len(expected.columns) and not calls[["boundary_tie","undefined_weights"]].any().any()
        assert max(errors)<1e-12 and d_error<1e-12
        # The stored PCA is float32. Quantify the difference when the original
        # distance engine operates directly at that precision.
        ref32 = anndata.AnnData(ref.X.astype("float32"), dtype="float32", obs=ref.obs.copy())
        query32 = anndata.AnnData(query.X.astype("float32"), dtype="float32", obs=query.obs.copy())
        model32 = upstream.weighted_knn_trainer(ref32,"X",n_neighbors=k)
        labels32,uncert32,indices32 = upstream.weighted_knn_transfer(
            query32,"X",ref32.obs,"label_",model32,threshold=cutoff if cutoff is not None else 1,
            pred_unknown=cutoff is not None)
        precision = dict(changed_neighbor_positions=int(np.count_nonzero(indices32!=indices)),
                         changed_annotation_calls=int(np.count_nonzero(labels32.to_numpy()!=expected.to_numpy())),
                         max_uncertainty_difference=float(np.max(np.abs(uncert32.to_numpy(float)-uncertainty.to_numpy(float)))))
        runs.append(dict(k=k,min_probability=cutoff,neighbor_ids_and_ranks_matched=len(neighbors),
                         annotation_calls_matched=len(calls),max_uncertainty_error=float(max(errors)),
                         max_distance_error=d_error,unknown_calls=int((calls.label=="Unknown").sum()),
                         original_stored_float32_vs_float64=precision))
    return dict(source=SOURCE,source_sha256=SOURCE_HASH,jar_sha256=sha(jar),
                dataset="Scanpy pbmc68k_reduced (packaged PBMC control)",dataset_sha256=sha(dataset),dataset_bytes=dataset.stat().st_size,
                reference_cells=ref.n_obs,query_cells=query.n_obs,latent_axes=query.n_vars,
                annotations=list(annotations.columns),dataset_has_shared_precomputed_pca=True,
                versions=dict(scanpy=sc.__version__,sklearn=sklearn.__version__,pandas=pd.__version__,numpy=np.__version__,anndata=anndata.__version__),runs=runs)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("java",type=Path);p.add_argument("jar",type=Path);p.add_argument("new_work",type=Path)
    args=p.parse_args()
    result=compare(args.java.resolve(),args.jar.resolve(),args.new_work.resolve())
    (args.new_work/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result))
