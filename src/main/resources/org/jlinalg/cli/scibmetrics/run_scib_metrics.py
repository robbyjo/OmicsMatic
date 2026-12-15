# SPDX-License-Identifier: GPL-3.0-or-later
"""Run scib-metrics' original Benchmarker on user-selected H5AD embeddings."""
import argparse
from dataclasses import fields
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import warnings
from importlib import metadata

TREES = {"0.3.3": "32c3cbdb0911561ca45cdc9d84abfd19e21f7cd965ccd1f37b48cf0363886f3b",
         "0.5.0": "1091103badb7f6b016c443c19fe1dc65dad56d060c50f6837246d684a47d5f3a"}
R020 = {"isolated_labels", "nmi_ari_cluster_labels_leiden", "silhouette_label", "clisi_knn",
        "silhouette_batch", "ilisi_knn", "kbet_per_label", "graph_connectivity"}


class Unavailable(Exception):
    pass


def source_tree(package):
    root = Path(package.__file__).parent
    digest = hashlib.sha256()
    for file in sorted(root.rglob("*.py"), key=lambda p: p.relative_to(root).as_posix()):
        digest.update((file.relative_to(root).as_posix() + "\0" + hashlib.sha256(file.read_bytes()).hexdigest() + "\n").encode())
    return digest.hexdigest()


def load_data(args, names):
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    from scipy import sparse
    from anndata._io.specs import read_elem

    with h5py.File(args.h5ad, "r") as h:
        if "obs" not in h or "obsm" not in h:
            raise ValueError("Provide an H5AD containing obs metadata and obsm coordinate arrays")
        group = h["obs"]
        cols = list(dict.fromkeys([args.batch_col, args.label_col]))
        if group.attrs.get("encoding-version") == "0.2.0" and group.attrs.get("_index") in group:
            index = read_elem(group[group.attrs["_index"]])
            for col in cols:
                if col not in group:
                    raise ValueError("Missing H5AD obs column " + col)
            obs = pd.DataFrame({col: read_elem(group[col]) for col in cols}, index=index)
        else:
            obs = read_elem(group).loc[:, cols].copy()
        if not len(obs) or not obs.index.is_unique:
            raise ValueError("H5AD cell identifiers must be nonempty and unique")
        if obs[cols].isna().any().any():
            raise ValueError("Complete the batch and biological labels for every selected cell")
        arrays = {}
        for name in dict.fromkeys(names + ([args.pre_embedding] if args.pre_embedding else [])):
            if name not in h["obsm"]:
                raise ValueError("Restore embedding obsm[%r] or choose an existing key" % name)
            coords = read_elem(h["obsm"][name])
            if isinstance(coords, pd.DataFrame):
                if not coords.index.equals(obs.index):
                    raise ValueError("Embedding has different cell IDs: " + name)
                coords = coords.to_numpy()
            if sparse.issparse(coords) or not isinstance(coords, np.ndarray) or coords.ndim != 2 or coords.shape[0] != len(obs):
                raise ValueError("Provide a dense cells by components coordinate array for " + name)
            if coords.shape[1] == 0 or coords.dtype.kind not in "fiu" or not np.isfinite(coords).all():
                raise ValueError("Provide finite numeric coordinates for " + name)
            arrays[name] = coords
        if args.pre_embedding:
            data = ad.AnnData(obs=obs, obsm=arrays, shape=(len(obs), 0))
        else:
            if "X" not in h:
                raise ValueError("Supply --pre-embedding from obsm or provide the expression matrix for upstream PCA")
            x = read_elem(h["X"])
            data = ad.AnnData(X=x, dtype=x.dtype, obs=obs, obsm=arrays)
    return data


def selected_metrics(args, bio, batch):
    if args.profile == "standard" and not args.metrics:
        return bio(), batch()
    chosen = R020 if args.profile == "r020" else set(args.metrics.split(","))
    def make(cls):
        return cls(**{f.name: f.name in chosen for f in fields(cls)})
    return make(bio), make(batch)


def prepare_r020(data, names, messages):
    import pandas as pd
    original = data.n_obs
    while True:
        kept = []
        for key in names:
            frame = pd.DataFrame(data.obsm[key], index=data.obs_names)
            kept.append(set(frame.index[~frame.duplicated(keep="first")]))
        common = kept[0].intersection(*kept[1:])
        if len(common) == data.n_obs:
            break
        # The deposited analysis uses Python set iteration order only when it drops rows.
        data = data[list(common)].copy()
    if data.n_obs != original:
        messages.append("The R020 duplicate filter removed %d cells. Python hash seed %s determines the retained row order; the study did not report a hash seed." %
                        (original - data.n_obs, os.environ.get("PYTHONHASHSEED", "unset")))
    return data


def prune_r020(bench, names, messages):
    import numpy as np
    for key in names:
        data = bench._emb_adatas[key]
        distances = data.obsp["90_distances"]
        observed = np.unique(distances.nonzero()[0], return_counts=True)[1]
        if len(np.unique(observed)) > 1:
            keep = np.diff(distances.indptr) == 89
            bench._emb_adatas[key] = data[keep].copy()
            messages.append("R020 retained %d of %d cells for %s using the 89-entry CSR neighborhood condition." %
                            (int(keep.sum()), len(keep), key))


def family_only(bench, scaled):
    """Expose a measured family when the original two-family Total is undefined."""
    import pandas as pd
    from sklearn.preprocessing import MinMaxScaler
    from scib_metrics.benchmark._core import metric_name_cleaner
    raw = bench._results
    data = raw.drop(columns="Metric Type").T.astype(float)
    if scaled:
        data = pd.DataFrame(MinMaxScaler().fit_transform(data), index=data.index, columns=data.columns)
    family = raw["Metric Type"].iloc[0]
    data[family] = data.mean(axis=1)
    data.loc["Metric Type"] = [*raw["Metric Type"].tolist(), "Aggregate score"]
    data.index.name = "Embedding"
    return data.rename(columns=metric_name_cleaner)


def run(args):
    try:
        import jax
        import pandas as pd
        import scib_metrics
        from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection
    except (ImportError, OSError, AttributeError, ValueError) as exc:
        raise Unavailable("Select a Python with pinned scib-metrics, Scanpy, JAX and numerical dependencies. " + str(exc)) from exc
    edition = metadata.version("scib-metrics")
    digest = source_tree(scib_metrics)
    if edition != args.edition or digest != TREES[args.edition]:
        raise Unavailable("Install the unmodified scib-metrics %s wheel. Found version %s, module tree %s" % (args.edition, edition, digest))
    names = args.embeddings.split(",")
    messages = []
    data = load_data(args, names)
    initial = data.n_obs
    if args.profile == "r020":
        data = prepare_r020(data, names, messages)
    if not args.pre_embedding and "X_pca" in names:
        messages.append("Original Benchmarker.prepare computes PCA on X and overwrites the selected X_pca embedding. Supply --pre-embedding to use saved coordinates.")
    biol, batch = selected_metrics(args, BioConservation, BatchCorrection)
    if biol.nmi_ari_cluster_labels_leiden:
        if args.leiden_seed is None:
            messages.append("Upstream Leiden resolution search uses an unseeded igraph RNG. NMI, ARI and aggregates can differ on repeat runs. Set --leiden-seed for a deterministic comparison.")
        else:
            import igraph
            import random
            igraph.set_random_number_generator(random.Random(args.leiden_seed))
    bench = Benchmarker(data, batch_key=args.batch_col, label_key=args.label_col,
                        embedding_obsm_keys=names, pre_integrated_embedding_obsm_key=args.pre_embedding,
                        bio_conservation_metrics=biol, batch_correction_metrics=batch, n_jobs=args.n_jobs)
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("default")
        bench.prepare()
        if args.profile == "r020":
            prune_r020(bench, names, messages)
        try:
            bench.benchmark()
        except ValueError as exc:
            if "Non-hashable static arguments" in str(exc) and "_one_hot" in str(exc):
                raise Unavailable("The selected JAX/JAXLIB cannot execute scib-metrics' categorical one_hot. Install matching CPU JAX and JAXLIB 0.4.7 as described in docs/scib-metrics-runtime.md and retry.") from exc
            raise
        categories = set(bench._results["Metric Type"])
        if len(categories) == 1:
            messages.append("Only one metric family was requested. The original composite requires both families. The score tables give the measured metrics and their family mean.")
        for scaled, name in [(False, "raw"), (True, "scaled")]:
            frame = bench.get_results(min_max_scale=scaled, clean_names=True) if len(categories) == 2 else family_only(bench, scaled)
            missing = int(frame.drop(index="Metric Type").isna().to_numpy().sum())
            if missing:
                messages.append("The %s score table contains %d undefined values. Check batch and label support for the affected metrics." % (name, missing))
            if name == "raw":
                metrics = [k for k in frame if frame.loc["Metric Type", k] != "Aggregate score"]
                constant = [k for k in metrics if frame.drop(index="Metric Type")[k].nunique() == 1]
                if constant:
                    messages.append("Min-max scaling gives zero for constant metric columns: " + ", ".join(constant) + ". Use scores-raw.tsv for their original values.")
            frame.to_csv("scores-" + name + ".tsv", sep="\t", index_label="Embedding", na_rep="NA", lineterminator="\n")
        seen = set()
        for note in notes:
            if issubclass(note.category, (RuntimeWarning, UserWarning)) and not issubclass(note.category, (DeprecationWarning, FutureWarning)):
                message = " ".join(str(note.message).split())
                if message not in seen:
                    messages.append("Upstream %s: %s" % (note.category.__name__, message))
                    seen.add(message)
    sizes = [{"Embedding": key, "input_cells": initial, "prepared_cells": data.n_obs,
              "scored_cells": bench._emb_adatas[key].n_obs, "input_dtype": str(data.obsm[key].dtype),
              "scored_dtype": str(bench._emb_adatas[key].X.dtype)} for key in names]
    pd.DataFrame(sizes).to_csv("embedding-sizes.tsv", sep="\t", index=False, lineterminator="\n")
    versions = {pkg: metadata.version(pkg) for pkg in ("scib-metrics","anndata","scanpy","numpy","pandas","scipy","jax","jaxlib","chex",
        "pynndescent","umap-learn","scikit-learn","h5py","numba","igraph","plottable")}
    info = {"edition": edition, "source_tree_sha256": digest, "python": platform.python_version(), "versions": versions,
            "jax_backend": jax.default_backend(), "jax_x64": bool(jax.config.jax_enable_x64), "profile": args.profile,
            "labels": args.label_col, "batches": args.batch_col, "pre_embedding": args.pre_embedding,
            "n_jobs": args.n_jobs, "leiden_seed": args.leiden_seed, "python_hash_seed": os.environ.get("PYTHONHASHSEED"), "n_cells": initial,
            "n_embeddings": len(names), "embeddings": names, "metric_functions": list(bench._results.index),
            "original_get_results_default_min_max_scale": True, "complete_family_composite": len(categories)==2, "warnings": messages}
    Path("runtime.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    for name in ("h5ad","edition","profile","batch-col","label-col","embeddings"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--leiden-seed", type=int)
    parser.add_argument("--metrics")
    parser.add_argument("--pre-embedding")
    parser.add_argument("--n-jobs", type=int, default=1)
    try:
        run(parser.parse_args())
    except Unavailable as exc:
        print("SKIP3: " + " ".join(str(exc).split()), file=sys.stderr)
        return 3
    except (ModuleNotFoundError, ImportError) as exc:
        print("SKIP3: Install the original runtime dependency for the selected metrics: " + str(exc), file=sys.stderr)
        return 3
    except Exception as exc:
        print("FAIL2: %s: %s. Check the original metric requirements, group sizes, graph and scib-metrics.log." %
              (type(exc).__name__, " ".join(str(exc).split())), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
