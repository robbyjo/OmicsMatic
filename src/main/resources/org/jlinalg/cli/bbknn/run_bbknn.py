# SPDX-License-Identifier: GPL-3.0-or-later
"""Call the published BBKNN matrix functions on a cell embedding and batch labels."""
import argparse
import csv
import gzip
import json
import platform
import sys
import warnings
from pathlib import Path


def rows(path):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        header = next(reader, [])
        if not header or len(header) != len(set(header)):
            raise ValueError("Input requires a TSV header with unique column names")
        yield header
        for index, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError("Wrong column count on row {} in {}".format(index, path))
            yield row


def tabular(args, np):
    data = rows(args.embedding)
    header = next(data)
    if len(header) < 2 or any(not s for s in header[1:]):
        raise ValueError("Supply an embedding with cell IDs and at least one named numeric dimension")
    cells, matrix = [], []
    for row in data:
        cells.append(row[0])
        matrix.append([float(v) for v in row[1:1+args.n_pcs]])
    metadata = rows(args.metadata)
    names = next(metadata)
    try:
        cell_col, batch_col = names.index(args.cell_col), names.index(args.batch_col)
    except ValueError:
        raise ValueError("Check --cell-col and --batch-col against the metadata header")
    lookup = {}
    for row in metadata:
        cell = row[cell_col]
        if not cell or cell in lookup:
            raise ValueError("Metadata cell IDs must be nonempty and unique")
        lookup[cell] = row[batch_col]
    if not set(cells).issubset(lookup):
        raise ValueError("Every embedded cell must have a metadata row with the same ID")
    return cells, [lookup[cell] for cell in cells], np.asarray(matrix, dtype=np.float64)


def h5_input(args, np):
    import h5py
    # Reading individual H5AD elements avoids loading the expression matrix.
    try:
        from anndata.io import read_elem
    except ImportError:
        from anndata._io.specs import read_elem
    with h5py.File(args.h5ad, "r") as handle:
        if "obs" not in handle or "obsm" not in handle:
            raise ValueError("H5AD must contain obs and obsm")
        obs = handle["obs"]
        rep = handle["obsm"]
        def column(node):
            if isinstance(node,h5py.Dataset):
                return list(node[...])
            if "codes" in node and "categories" in node:
                labels=column(node["categories"])
                return [labels[int(i)] if int(i)>=0 else None for i in node["codes"][...]]
            if "values" in node and "mask" in node:
                return [None if missing else value for value,missing in zip(column(node["values"]),node["mask"][...])]
            return list(read_elem(node))
        if isinstance(obs,h5py.Dataset) and isinstance(rep,h5py.Dataset):
            # Early AnnData files use compound HDF5 fields, with category names in uns.
            if not obs.dtype.names or not rep.dtype.names or "index" not in obs.dtype.names or args.batch_col not in obs.dtype.names or args.use_rep not in rep.dtype.names:
                raise ValueError("Check the legacy H5AD obs field, batch column and obsm representation")
            cells=list(obs.fields("index")[...])
            batches=list(obs.fields(args.batch_col)[...])
            categories=args.batch_col+"_categories"
            if "uns" in handle and categories in handle["uns"]:
                levels=column(handle["uns"][categories])
                batches=[levels[int(i)] if int(i)>=0 else None for i in batches]
            embedding=rep.fields(args.use_rep)[...][:,:args.n_pcs]
        else:
            if args.use_rep not in rep or args.batch_col not in obs:
                raise ValueError("Check --use-rep against obsm and --batch-col against obs")
            id_name=obs.attrs.get("_index","_index")
            if isinstance(id_name,bytes): id_name=id_name.decode("utf-8")
            if id_name not in obs:
                raise ValueError("H5AD obs has no readable cell index")
            cells=column(obs[id_name])
            node=obs[args.batch_col]
            batches=column(node)
            if "__categories" in obs and args.batch_col in obs["__categories"] and isinstance(node,h5py.Dataset):
                levels=column(obs["__categories"][args.batch_col])
                batches=[levels[int(i)] if int(i)>=0 else None for i in batches]
            node=rep[args.use_rep]
            if isinstance(node,h5py.Dataset) and node.ndim==2:
                embedding=node[:, :args.n_pcs]
            else:
                embedding=read_elem(node)
        if hasattr(embedding, "toarray"):
            embedding=embedding[:, :args.n_pcs].toarray()
        elif hasattr(embedding, "to_numpy"):
            embedding=embedding.to_numpy()
    return cells, batches, np.asarray(embedding)


def parse():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edition",required=True,choices=["1.4.1","1.5.1"])
    for field in ["embedding","metadata","h5ad"]:
        parser.add_argument("--"+field)
    parser.add_argument("--use-rep",default="X_pca")
    parser.add_argument("--cell-col",default="cell")
    parser.add_argument("--batch-col",default="batch")
    parser.add_argument("--metric")
    parser.add_argument("--neighbors-within-batch",type=int,default=3)
    parser.add_argument("--n-pcs",type=int,default=50)
    parser.add_argument("--trim",type=int)
    parser.add_argument("--n-trees",type=int,default=10)
    parser.add_argument("--pynndescent-n-neighbors",type=int)
    parser.add_argument("--pynndescent-random-state",type=int)
    parser.add_argument("--set-op-mix-ratio",type=float,default=1)
    parser.add_argument("--local-connectivity",type=float,default=1)
    for key in ["approx","use-annoy","use-faiss"]:
        parser.add_argument("--"+key,choices=["true","false"])
    return parser.parse_args()


def perform(args, bbknn, np, pd, scipy, versions):
    import contextlib
    import io
    from scipy.io import mmwrite
    cells, batches, data = h5_input(args,np) if args.h5ad else tabular(args,np)
    def label(value):
        if pd.isna(value):
            return ""
        return value.decode("utf-8") if isinstance(value,bytes) else str(value)
    cells=[label(i) for i in cells]
    batches=[label(i) for i in batches]
    if not cells or not all(cells) or len(set(cells)) != len(cells):
        raise ValueError("Cell IDs must be nonempty and unique")
    if len(batches) != len(cells) or not all(batches):
        raise ValueError("Every cell needs a nonempty batch label")
    if data.ndim != 2 or data.shape[0] != len(cells) or data.shape[1] < 1 or not np.isfinite(data).all():
        raise ValueError("Supply a finite numeric embedding with one row per cell")
    kwargs = {"neighbors_within_batch":args.neighbors_within_batch,"n_pcs":args.n_pcs,"trim":args.trim,
              "set_op_mix_ratio":args.set_op_mix_ratio,"local_connectivity":args.local_connectivity}
    if args.metric is not None:
        kwargs["metric"]=args.metric
    for key in ["approx","use_faiss"]:
        if getattr(args,key) is not None: kwargs[key]=getattr(args,key)=="true"
    if args.edition=="1.4.1":
        method=bbknn.bbknn_pca_matrix
        kwargs["n_trees"]=args.n_trees
    else:
        from bbknn.matrix import bbknn as method
        kwargs["annoy_n_trees"]=args.n_trees
        if args.use_annoy is not None: kwargs["use_annoy"]=args.use_annoy=="true"
        for key in ["pynndescent_n_neighbors","pynndescent_random_state"]:
            if getattr(args,key) is not None: kwargs[key]=getattr(args,key)
    stdout=io.StringIO()
    with warnings.catch_warnings(record=True) as notes, contextlib.redirect_stdout(stdout):
        warnings.simplefilter("default")
        distances,connectivities,params=method(data,batches,**kwargs)
    diagnostics=sorted({str(n.message) for n in notes if not issubclass(n.category,(DeprecationWarning,FutureWarning))})
    diagnostics.extend(line for line in stdout.getvalue().splitlines() if line.strip())
    if args.use_faiss=="true" and params["bbknn"]["computation"]=="cKDTree":
        diagnostics.append("The optional FAISS backend was unavailable; original BBKNN used SciPy cKDTree.")
    matrices={"distances":distances,"connectivities":connectivities}
    for key,matrix in matrices.items():
        if matrix.shape!=(len(cells),len(cells)) or not np.isfinite(matrix.data).all():
            raise ValueError("Original BBKNN returned an invalid "+key+" matrix")
        mmwrite(key+".mtx",matrix,precision=17,symmetry="general")
    with open("cells.tsv","w",encoding="utf-8",newline="") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(["cell","batch"])
        writer.writerows(zip(cells,batches))
    info={"edition":args.edition,"versions":versions,"python":platform.python_version(),
          "n_cells":len(cells),"n_batches":len(set(batches)),"n_embedding_dimensions_used":min(data.shape[1],args.n_pcs),
          "distances_nnz":int(distances.nnz),"connectivities_nnz":int(connectivities.nnz),
          "upstream_parameters":params,"effective_trim":10*args.neighbors_within_batch*len(set(batches)) if args.trim is None else args.trim,
          "input_representation":args.use_rep if args.h5ad else "TSV","requested_arguments":kwargs,"warnings":diagnostics}
    Path("runtime.json").write_text(json.dumps(info,default=lambda x:x.item(),indent=2)+"\n",encoding="utf-8")


def main():
    args=parse()
    try:
        try:
            from importlib import metadata
        except ImportError:
            import importlib_metadata as metadata
        version=metadata.version("bbknn")
        if version!=args.edition: raise ImportError("found bbknn "+version)
        import bbknn
        import numpy as np
        import pandas as pd
        import scipy
        from h5py import File
        import anndata
        names=["bbknn","numpy","pandas","scipy","scikit-learn","umap-learn","numba","annoy","anndata","h5py"]
        if args.edition=="1.5.1": names.append("pynndescent")
        versions={n:metadata.version(n) for n in names}
    except Exception as exc:
        print("Install bbknn=="+args.edition+" with compatible SciPy, scikit-learn, UMAP and AnnData; select that interpreter with --python. "+" ".join(str(exc).split()),file=sys.stderr)
        return 3
    try:
        perform(args,bbknn,np,pd,scipy,versions)
    except TypeError as exc:
        if "n_jobs" in str(exc):
            print("The original cKDTree query requires SciPy with the n_jobs keyword (e.g. 1.7.3). Select a compatible --python environment.",file=sys.stderr)
            return 3
        print("Original BBKNN failed: "+" ".join(str(exc).split()),file=sys.stderr)
        return 2
    except Exception as exc:
        detail=" ".join(str(exc).split())
        if isinstance(exc,IndexError) and args.approx=="false" and args.neighbors_within_batch==1:
            detail += ". Original cKDTree can return a 1-D result for one neighbor. For exact Euclidean geometry use --metric l2 (sklearn KDTree), or select another original backend."
        print("Original BBKNN failed: "+type(exc).__name__+": "+detail,file=sys.stderr)
        return 2
    return 0


if __name__=="__main__":
    sys.exit(main())
