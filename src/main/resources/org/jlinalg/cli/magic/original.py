# SPDX-License-Identifier: GPL-3.0-or-later
"""Run magic-impute 3.0.0 on the supplied cells-by-genes values."""
import csv
import sys
import warnings
from importlib import metadata
from pathlib import Path


def unique_names(names, kind):
    names = list(names)
    if not names or any(not isinstance(v, str) or not v or any(c in v for c in "\t\r\n") for v in names):
        raise ValueError(f"{kind} must contain nonempty text identifiers without tabs or newlines")
    if len(set(names)) != len(names):
        raise ValueError(f"{kind} must be unique")
    return names


def dependencies(h5ad):
    try:
        if metadata.version("magic-impute") != "3.0.0":
            raise RuntimeError("Expected magic-impute 3.0.0")
        import magic
        import numpy
        import pandas
        import scipy.sparse
        if h5ad:
            import anndata
    except Exception as exc:
        print("SKIP3. Cannot load the requested Python package or dependency: " + str(exc), file=sys.stderr)
        sys.exit(3)
    return magic, numpy, pandas, scipy.sparse


def load_input(path, layer, h5ad, pd, np, sparse):
    if h5ad:
        import anndata
        data = anndata.read_h5ad(path)
        if layer:
            if layer not in data.layers:
                raise ValueError("Requested --layer is absent from the H5AD file")
            data = anndata.AnnData(X=data.layers[layer], obs=data.obs.iloc[:, :0], var=data.var.iloc[:, :0])
        ids = unique_names(data.obs_names, "H5AD cell IDs")
        genes = unique_names(data.var_names, "H5AD gene names")
        x = data.X
        if x is None or x.dtype.kind not in "iuf":
            raise ValueError("Provide a numeric H5AD X matrix or name a numeric --layer")
    else:
        with open(path, encoding="utf-8", newline="") as f:
            header = next(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE), [])
        if len(header) < 2 or header[0] != "cell":
            raise ValueError("The expression TSV must begin with cell followed by gene names")
        unique_names(header, "Column names")
        genes = header[1:]
        data = pd.read_csv(path, sep="\t", dtype={"cell": str}, keep_default_na=False,
                           quoting=csv.QUOTE_NONE, skip_blank_lines=False, float_precision="round_trip")
        if list(data.columns) != header or not isinstance(data.index,pd.RangeIndex):
            raise ValueError("Inconsistent expression table header or row widths")
        ids = unique_names(data.pop("cell"), "Cell IDs")
        data = data.astype("float64")
        data.index = pd.Index(ids,name="cell")
        x = data.to_numpy(copy=False)
    values = x.data if sparse.issparse(x) else np.asarray(x)
    if not np.isfinite(values).all():
        raise ValueError("Expression values must be finite")
    if len(ids) < 2:
        raise ValueError("At least two cells are required to build a graph")
    return data, ids, genes


def write_graph(operator, ids, outdir, sparse, np):
    affinity = sparse.csr_matrix(operator.graph.K)
    transition = sparse.csr_matrix(operator.diff_op)
    affinity.sort_indices()
    transition.sort_indices()
    if affinity.shape != (len(ids),len(ids)) or transition.shape != affinity.shape:
        raise ValueError("The fitted graph dimensions differ from the input cell count")
    with (outdir / "graph.tsv").open("w", encoding="utf-8", newline="") as f:
        f.write("cell\tneighbor\taffinity\ttransition\n")
        for row, label in enumerate(ids):
            i,j = affinity.indptr[row:row+2]
            k,l = transition.indptr[row:row+2]
            a = dict(zip(affinity.indices[i:j],affinity.data[i:j]))
            p = dict(zip(transition.indices[k:l],transition.data[k:l]))
            for col in sorted(a.keys() | p.keys()):
                av,pv = a.get(col,0),p.get(col,0)
                if av != 0 or pv != 0:
                    f.write(f"{label}\t{ids[col]}\t{av:.17g}\t{pv:.17g}\n")


def run(args):
    fmt,path,layer,gene_path,knn,knn_max,decay,t,n_pca,solver,seed,graph,dir_name = args
    dest = Path(dir_name)
    magic,np,pd,sparse = dependencies(fmt=="h5ad")
    data,ids,features = load_input(path,layer,fmt=="h5ad",pd,np,sparse)
    selected = None
    if gene_path:
        selected = unique_names(Path(gene_path).read_text(encoding="utf-8").splitlines(),"Requested genes")
        if not set(selected).intersection(features):
            raise ValueError("None of the requested genes is present in the expression matrix")
    seed = int(seed)
    np.random.seed(seed)
    op = magic.MAGIC(knn=int(knn),knn_max=None if knn_max=="none" else int(knn_max),
                     decay=None if decay=="none" else float(decay),t="auto" if t=="auto" else int(t),
                     n_pca=None if n_pca=="none" else int(n_pca),solver=solver,random_state=seed,
                     n_jobs=1,verbose=0)
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("default")
        result = op.fit_transform(data,genes=selected)
    if fmt=="h5ad":
        columns=list(result.var_names); result_ids=list(result.obs_names)
        values=result.X.toarray() if sparse.issparse(result.X) else np.asarray(result.X)
    else:
        columns=list(result.columns); result_ids=list(result.index); values=result.to_numpy(copy=False)
    wanted = set(selected) if selected is not None else None
    expected = [g for g in features if wanted is None or g in wanted]
    if columns!=expected or result_ids!=ids or values.shape!=(len(ids),len(expected)):
        raise ValueError("Original MAGIC returned unexpected cell or gene labels")
    if not np.isfinite(values).all():
        raise ValueError("Original MAGIC returned nonfinite imputed values. Check input variability, duplicated cells and graph parameters")
    pd.DataFrame(values,index=pd.Index(ids,name="cell"),columns=columns).to_csv(
        dest/"imputed.tsv",sep="\t",float_format="%.17g",lineterminator="\n")
    if graph=="true":
        write_graph(op,ids,dest,sparse,np)
    messages=list(dict.fromkeys(f"{w.category.__name__}: {w.message}".replace("\n"," ").replace("\r"," ") for w in notes))
    if messages:
        (dest/"source-warnings.txt").write_text("\n".join(messages)+"\n",encoding="utf-8")
    settings=dict(format=fmt,layer=layer,python=sys.version.split()[0],cells=len(ids),input_genes=len(features),
                  reported_genes=len(columns),seed=seed,requested_knn=knn,requested_knn_max=knn_max,
                  resolved_knn_max=op.knn_max,requested_t=t,requested_decay=decay,requested_n_pca=n_pca,
                  requested_solver=solver,graph_reduced_columns=op.graph.data_nu.shape[1])
    for package in ("magic-impute","graphtools","scprep","pandas","numpy","scikit-learn","scipy"):
        settings[package]=metadata.version(package)
    with (dest/"settings.tsv").open("w",encoding="utf-8",newline="") as f:
        f.write("key\tvalue\n")
        for key,value in settings.items(): f.write(f"{key}\t{value}\n")


if __name__=="__main__":
    try:
        run(sys.argv[1:])
    except Exception as exc:
        print("FAIL2. "+type(exc).__name__+": "+str(exc).replace("\n"," "),file=sys.stderr)
        sys.exit(2)
