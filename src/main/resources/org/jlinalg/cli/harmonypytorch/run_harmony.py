# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a verified Harmony-PyTorch release on an identified cell embedding."""
import argparse
import csv
import gzip
import hashlib
import inspect
import json
import platform
import sys
import warnings
from importlib import metadata
from pathlib import Path

TREES = {"0.1.7": "23c8991610d6da00faa3fc31ce979db0f6e8997f0795db8736086f79fad25dc3",
         "0.1.8": "5cd391615cacc4f7fe980594401e8dbb96b55d833ae41f6dd2419b1d0c75f08f"}


class Unavailable(Exception):
    pass


def source_hash(package):
    root = Path(package.__file__).parent
    digest = hashlib.sha256()
    for file in sorted(root.rglob("*.py"), key=lambda f: f.relative_to(root).as_posix()):
        digest.update((file.relative_to(root).as_posix() + "\0" + hashlib.sha256(file.read_bytes()).hexdigest() + "\n").encode())
    return digest.hexdigest()


def checked_header(file):
    opener = gzip.open if str(file).lower().endswith(".gz") else open
    with opener(file, "rt", encoding="utf-8-sig", newline="") as stream:
        columns = next(csv.reader(stream, delimiter="\t"), [])
    if not columns or any(not c for c in columns) or len(set(columns)) != len(columns):
        raise ValueError("Supply a TSV with distinct nonempty column names in " + str(file))
    return columns


def text_input(args, keys):
    import numpy as np
    import pandas as pd
    names = checked_header(args.embedding)
    meta_names = checked_header(args.metadata)
    if len(names) < 2:
        raise ValueError("Supply a cell ID and at least one embedding dimension")
    if args.cell_col in keys or args.cell_col not in meta_names or not set(keys).issubset(meta_names):
        raise ValueError("Provide the metadata cell ID and distinct selected batch columns")
    frame = pd.read_csv(args.embedding, sep="\t", dtype={names[0]:str}, keep_default_na=False, float_precision="round_trip")
    obs = pd.read_csv(args.metadata, sep="\t", usecols=[args.cell_col]+keys, dtype=str, keep_default_na=False)
    ids = pd.Index(frame.pop(names[0]), name="cell")
    labels = obs.set_index(args.cell_col)
    if not labels.index.is_unique or (labels.index == "").any():
        raise ValueError("Provide distinct nonempty metadata cell IDs")
    if not ids.isin(labels.index).all():
        raise ValueError("Supply metadata for every embedding cell ID")
    return ids, names[1:], np.ascontiguousarray(frame.to_numpy(dtype=np.float64)), labels.loc[ids, keys].copy()


def h5_input(args, keys):
    import numpy as np
    import pandas as pd
    import h5py
    from anndata._io.specs import read_elem
    with h5py.File(args.h5ad, "r") as h:
        if "obs" not in h or "obsm" not in h or args.use_rep not in h["obsm"]:
            raise ValueError("Restore the selected .obsm embedding and the .obs batch metadata")
        table = h["obs"]
        if table.attrs.get("encoding-version") == "0.2.0" and table.attrs.get("_index") in table:
            ids = pd.Index(read_elem(table[table.attrs["_index"]]), name="cell")
            if not set(keys).issubset(table):
                raise ValueError("Missing one or more H5AD batch fields: " + ", ".join(keys))
            meta = pd.DataFrame({k: read_elem(table[k]) for k in keys},index=ids)
        else:
            meta = read_elem(table).loc[:,keys].copy()
            ids = meta.index.rename("cell")
        coords = read_elem(h["obsm"][args.use_rep])
        if isinstance(coords, pd.DataFrame):
            if not coords.index.equals(ids):
                raise ValueError("H5AD embedding and observations have different cell IDs")
            return ids, list(map(str,coords.columns)), coords.to_numpy(), meta
        if not isinstance(coords,np.ndarray) or coords.ndim!=2:
            raise ValueError("Select a dense two-dimensional cells-by-components .obsm array")
        return ids, ["dim%d" % (i+1) for i in range(coords.shape[1])], coords, meta


def classify(args, ids, corrected):
    import numpy as np
    import pandas as pd
    from pynndescent import PyNNDescentTransformer
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.pipeline import make_pipeline

    def read(file, columns):
        if checked_header(file) != columns:
            raise ValueError("Expected columns %s in %s" % (columns, file))
        return pd.read_csv(file, sep="\t", dtype=str, keep_default_na=False)

    ref = read(args.reference, ["cell", "label"]).set_index("cell")["label"]
    levels = pd.Index(read(args.levels, ["label"])["label"])
    if not ref.index.is_unique or not levels.is_unique or (ref.index == "").any() or (levels == "").any():
        raise ValueError("Supply distinct nonempty training cell IDs and category levels")
    if not ref.index.isin(ids).all() or not ref.isin(levels).all():
        raise ValueError("Every training cell must belong to the embedding and every training label to --levels")
    if len(ref) < 5 or args.n_neighbors < 5:
        raise ValueError("The P093 classifier requires five reference neighbors for each cell")
    # The publication wrapper takes its training subset in embedding order and encodes labels by category index.
    keep = ids.isin(ref.index)
    ordered_ids = ids[keep]
    y = levels.get_indexer(ref.loc[ordered_ids])
    pipeline = make_pipeline(PyNNDescentTransformer(n_neighbors=args.n_neighbors, parallel_batch_queries=True),
                             KNeighborsClassifier(metric="precomputed", weights=args.weights))
    pipeline.fit(corrected[keep], y)
    transformer, classifier = pipeline.steps[0][1], pipeline.steps[1][1]
    # predict and predict_proba each transform the query in the authors' pipeline. Capture both actual graphs.
    graph = transformer.transform(corrected)
    prediction = classifier.predict(graph)
    distance, neighbor = classifier.kneighbors(graph)
    del graph
    graph = transformer.transform(corrected)
    probability = classifier.predict_proba(graph).max(axis=1)
    p_distance, p_neighbor = classifier.kneighbors(graph)
    del graph
    def neighbors(file, near, dist):
        table = pd.DataFrame({"cell":np.repeat(ids.to_numpy(), near.shape[1]),
                              "reference_cell":ordered_ids.to_numpy()[near.ravel()],
                              "distance":dist.ravel().astype(np.float64)})
        table.to_csv(file, sep="\t", index=False)
    pd.DataFrame({"cell":ids, "prediction":levels.to_numpy()[prediction],
                  "probability":probability}).to_csv("predictions.tsv", sep="\t", index=False)
    neighbors("neighbors.tsv", neighbor, distance)
    equal = np.array_equal(neighbor,p_neighbor) and np.array_equal(distance,p_distance)
    if not equal:
        neighbors("probability-neighbors.tsv", p_neighbor, p_distance)
    return {"candidate_neighbors":args.n_neighbors, "voters":classifier.n_neighbors,"weights":args.weights,
            "label_levels":len(levels), "training_cells":len(ref),"scored_cells":len(ids),
            "prediction_probability_neighbors_identical":bool(equal),
            "pynndescent":metadata.version("pynndescent"),"numba":metadata.version("numba")}


def run(args):
    try:
        import harmony
        from harmony import harmonize
        from harmony.utils import get_batch_codes
        import numpy as np
        import pandas as pd
        import torch
    except (ImportError, AttributeError, OSError) as exc:
        raise Unavailable("Install the selected harmony-pytorch wheel and its PyTorch, NumPy, pandas and scikit-learn dependencies: " + str(exc)) from exc
    edition = metadata.version("harmony-pytorch")
    digest = source_hash(harmony)
    if edition != args.edition or digest != TREES[args.edition]:
        raise Unavailable("Install the unmodified harmony-pytorch==%s wheel. Found edition %s and source tree %s" % (args.edition,edition,digest))
    keys = args.batch_cols.split(",")
    ids,columns,x,obs = h5_input(args,keys) if args.h5ad else text_input(args,keys)
    if not len(ids) or not ids.is_unique or ids.hasnans or any(not str(v) for v in ids):
        raise ValueError("Supply unique nonempty embedding cell identifiers")
    if "cell" in columns or "cell" in keys or len(set(columns)) != len(columns):
        raise ValueError("Use distinct component and batch column names; output column 'cell' is reserved")
    if x.ndim!=2 or x.shape[0]!=len(ids) or x.shape[1]<1 or x.dtype.kind not in "fiu" or not np.isfinite(x).all():
        raise ValueError("Supply finite numeric coordinate arrays with one row per cell and at least one component")
    if obs.isna().any().any() or any((obs[k].astype(str) == "").any() for k in keys):
        raise ValueError("Supply complete nonempty batch values for each embedding cell")
    optnames = ("n_clusters","max_iter_harmony","max_iter_clustering","tol_harmony","tol_clustering","ridge_lambda",
                "sigma","block_proportion","theta","tau","correction_method","random_state","n_jobs","use_gpu")
    parameters = inspect.signature(harmonize).parameters
    chosen = {k:getattr(args,k) for k in optnames if getattr(args,k) is not None}
    params = {k:chosen.get(k,parameters[k].default) for k in optnames}
    n = len(ids)
    k = int(min(100,n/30)) if params["n_clusters"] is None else params["n_clusters"]
    if k<1 or k>n:
        raise ValueError("Original cluster count is %d for %d cells. Supply --n-clusters between 1 and the number of cells" % (k,n))
    if int(n*params["block_proportion"])<1:
        raise ValueError("Original clustering would have a zero-size update block. Increase --block-proportion to at least 1 / number of cells")
    messages = []
    key = keys[0] if len(keys)==1 else keys
    codes = get_batch_codes(obs,key)
    if len(keys)>1 and len(obs.drop_duplicates())>codes.nunique():
        messages.append("Different batch tuples share the same comma-joined original batch label. Recode those values and rerun to separate them.")
    if codes.nunique()<2:
        messages.append("One observed joint batch is available. Between-batch correction cannot be assessed.")
    zero_rows = int(np.sum(np.all(x==0,axis=1)))
    if zero_rows:
        messages.append("%d input cells have zero-norm coordinates. Inspect these cells when interpreting the correction." % zero_rows)
    device = "cpu"
    if params["use_gpu"]:
        if torch.cuda.is_available():
            device = "cuda"
        elif edition=="0.1.8" and hasattr(torch.backends,"mps") and torch.backends.mps.is_available():
            device = "mps"
        else:
            messages.append("The original GPU request fell back to CPU. Check the PyTorch accelerator installation to run on GPU.")
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("default")
        corrected = harmonize(x,obs,batch_key=key,**chosen)
    for note in notes:
        if issubclass(note.category,(RuntimeWarning,UserWarning)) and not issubclass(note.category,(DeprecationWarning,FutureWarning)):
            msg="Upstream %s: %s" % (note.category.__name__, " ".join(str(note.message).split()))
            if msg not in messages:messages.append(msg)
    if corrected.shape!=x.shape or not np.isfinite(corrected).all():
        raise ValueError("Original Harmony returned nonfinite or incomplete coordinates. Inspect the embedding, batches, regularization and cluster count")
    df=pd.DataFrame(corrected.astype(np.float64),index=ids,columns=columns)
    df.to_csv("corrected.tsv",sep="\t",index_label="cell")
    obs.loc[:,keys].to_csv("cells.tsv",sep="\t",index_label="cell")
    versions={name:metadata.version(name) for name in ("harmony-pytorch","torch","numpy","pandas","scipy","scikit-learn","threadpoolctl","psutil")}
    if args.h5ad:
        versions.update({name:metadata.version(name) for name in ("anndata","h5py")})
    record={"edition":edition,"source_tree_sha256":digest,"python":platform.python_version(),"versions":versions,
            "cells":n,"components":x.shape[1],"input_dtype":str(x.dtype),"corrected_dtype":str(corrected.dtype),
            "batch_columns":keys,"observed_joint_batches":int(codes.nunique()),"categorical_levels":int(codes.cat.categories.size),
            "cluster_count":k,"block_size":int(n*params["block_proportion"]),"options":params,"device":device,
            "effective_torch_threads":torch.get_num_threads(),"warnings":messages}
    if args.reference:
        record["expert"]=classify(args,ids,corrected)
        if not record["expert"]["prediction_probability_neighbors_identical"]:
            messages.append("The two original query transformations selected different neighbors or distances. Use probability-neighbors.tsv for the probabilities.")
    Path("runtime.json").write_text(json.dumps(record,allow_nan=False,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for name in ("edition","batch-cols"):parser.add_argument("--"+name,required=True)
    for name in ("h5ad","use-rep","metadata","cell-col","embedding","correction-method"):parser.add_argument("--"+name)
    for name in ("n-clusters","max-iter-harmony","max-iter-clustering","tau","n-jobs","random-state"):parser.add_argument("--"+name,type=int)
    for name in ("tol-harmony","tol-clustering","sigma","ridge-lambda","theta","block-proportion"):parser.add_argument("--"+name,type=float)
    parser.add_argument("--reference")
    parser.add_argument("--levels")
    parser.add_argument("--weights",choices=["uniform","distance"],default="uniform")
    parser.add_argument("--n-neighbors",type=int,default=15)
    parser.add_argument("--use-gpu",action="store_true",default=None)
    try:
        run(parser.parse_args())
    except (Unavailable, ImportError, metadata.PackageNotFoundError) as exc:
        print("SKIP3: "+str(exc).replace("\n"," "),file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print("FAIL2: %s: %s" % (type(exc).__name__,str(exc).replace("\n"," ")),file=sys.stderr)
        sys.exit(2)
