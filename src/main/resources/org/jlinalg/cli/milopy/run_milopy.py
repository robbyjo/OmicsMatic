# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the selected unmodified milopy core against a saved Scanpy graph."""
import argparse
import csv
import hashlib
import json
import platform
import sys
from importlib import metadata
from pathlib import Path

PINS = {
    "0.0.999": ("876df3f97f0784a39f887f2df9d811a3cfdb2655", "9814917cb72b42b836787e06c9e01e8363864abb3aa1449bc360d3d123bb38d1"),
    "0.1.1": ("296b5bfc3b3eabe801fc2641f4575dbbe8a7a447", "99bd1ec6f0935be1f2a72b24bfabe5c391aa8204e0b0667acf7cb6e9ef5c1742"),
}


class Unavailable(Exception):
    pass


def read_graph(file, edition, key, messages):
    import anndata as ad
    import h5py
    from scipy import sparse
    try:
        from anndata.io import read_elem
    except ImportError:
        from anndata.experimental import read_elem

    name = key or "neighbors"
    prefix = key + "_" if key else ""
    rep_key = "neighbors" if edition == "0.0.999" else name
    with h5py.File(file, "r") as h:
        if "obs" not in h or "obsp" not in h:
            raise ValueError("Provide an H5AD with cell metadata and the saved Scanpy connectivities/distances")
        obs = read_elem(h["obs"])
        if not obs.index.is_unique or len(obs) == 0:
            raise ValueError("H5AD requires nonempty, unique cell identifiers")
        if not all(isinstance(x, str) and x and not any(c in x for c in "\r\n\t") for x in obs.index):
            raise ValueError("Cell identifiers must be nonempty, single-line text without tabs")
        uns = {}
        for item in {name, rep_key}:
            params_path = "uns/" + item + "/params"
            if params_path in h:
                wanted = {}
                for param in ("n_neighbors", "use_rep"):
                    path = params_path + "/" + param
                    if path in h:
                        wanted[param] = read_elem(h[path])
                uns[item] = {"params": wanted}
        if "n_neighbors" not in uns.get(name, {}).get("params", {}):
            raise ValueError("Restore uns[%r]['params']['n_neighbors'] from the Scanpy graph" % name)
        rep = uns.get(rep_key, {}).get("params", {}).get("use_rep")
        if rep is None:
            rep = "X_pca"
            messages.append("Upstream uses X_pca because uns[%r]['params']['use_rep'] is absent." % rep_key)
        if rep_key != name:
            messages.append("milopy 0.0.999 reads the embedding from uns['neighbors'] when using the named graph %s." % name)
        obsp = {}
        for suffix in ("connectivities", "distances"):
            obj_key = prefix + suffix
            path = "obsp/" + obj_key
            if path not in h:
                raise ValueError("Restore the original sparse " + path + " matrix in the input H5AD")
            obj = read_elem(h[path])
            if not sparse.issparse(obj) or obj.shape != (len(obs), len(obs)):
                raise ValueError(path + " must be a square sparse matrix aligned to obs_names")
            obsp[obj_key] = obj
        use_x = edition != "0.0.999" and rep == "X"
        path = "X" if use_x else "obsm/" + rep
        if path not in h:
            raise ValueError("Restore the original coordinate matrix " + path)
        coords = read_elem(h[path])
        if use_x:
            data = ad.AnnData(X=coords, obs=obs, uns=uns, obsp=obsp)
        else:
            data = ad.AnnData(shape=(len(obs), 0), obs=obs, uns=uns, obsm={rep: coords}, obsp=obsp)
    return data, rep


def read_subset(file, known):
    with open(file, encoding="utf-8-sig", newline="") as stream:
        table = csv.reader(stream, delimiter="\t")
        if next(table, None) != ["sample"]:
            raise ValueError("--subset-samples requires a one-column TSV with header 'sample'")
        values = []
        for row in table:
            if len(row) != 1 or not row[0]:
                raise ValueError("Every --subset-samples row must contain one sample ID")
            values.append(row[0])
    if not values or len(values) != len(set(values)) or set(values) - set(known):
        raise ValueError("Use nonempty, unique --subset-samples IDs present in samples.tsv")
    return values


def write_table(table, path, missing="NA"):
    table.to_csv(path, sep="\t", index=False, na_rep=missing, lineterminator="\n")


def call_da(core, data, args, subset, messages):
    # rpy2 sends R warnings to a separate console stream. Preserve its original
    # output and include the diagnostics in the CLI status for headless users.
    from rpy2 import robjects as ro
    from rpy2.rinterface_lib import callbacks
    original = callbacks.consolewrite_warnerror
    records = []
    def capture(text):
        original(text)
        records.append(text)
    previous = ro.r('getOption("warn")')
    callbacks.consolewrite_warnerror = capture
    try:
        ro.r("options(warn=1)")
        core.DA_nhoods(data, design=args.design, model_contrasts=args.model_contrasts, subset_samples=subset,
                       add_intercept=args.add_intercept == "true")
    finally:
        ro.r["options"](warn=previous)
        callbacks.consolewrite_warnerror = original
    diagnostics = " ".join("".join(records).split())
    if diagnostics:
        messages.append("R diagnostics during differential abundance: " + diagnostics)


def run(args):
    try:
        import anndata
        import milopy
        from milopy import core
        import numpy as np
        import pandas as pd
        import scipy.io
        import rpy2.robjects as ro
        from rpy2.robjects.packages import isinstalled
    except (ImportError, OSError, ValueError) as exc:
        raise Unavailable("Select a Python with pinned milopy, Scanpy, AnnData, rpy2 and working R. " + str(exc)) from exc
    commit, expected = PINS[args.edition]
    digest = hashlib.sha256(Path(core.__file__).read_bytes()).hexdigest()
    if milopy.__version__ != args.edition or digest != expected:
        raise Unavailable("Install emdann/milopy@" + commit + " for --edition " + args.edition +
                          ". Found module edition " + str(milopy.__version__) + ", core SHA-256 " + digest)
    versions = {k: metadata.version(k) for k in ("milopy","anndata","scanpy","numpy","pandas","scipy","rpy2","h5py","scikit-learn")}
    versions["R"] = str(ro.r("R.version.string")[0])
    if args.stage == "da":
        for pkg in ("edgeR","limma","statmod"):
            if not isinstalled(pkg):
                raise Unavailable("Install R package " + pkg + " in the selected milopy R library and retry")
            versions[pkg] = str(ro.r('as.character(packageVersion("' + pkg + '"))')[0])
    messages = []
    data, rep = read_graph(args.h5ad, args.edition, args.neighbors_key, messages)
    if args.sample_col:
        if args.sample_col not in data.obs:
            raise ValueError("Sample column %r is absent from H5AD obs" % args.sample_col)
        sample_ids = data.obs[args.sample_col]
        labels = sample_ids.cat.categories if isinstance(sample_ids.dtype, pd.CategoricalDtype) else sample_ids.dropna().unique()
        if any(isinstance(value, str) and (not value or any(ch in value for ch in "\t\r\n")) for value in labels):
            raise ValueError("Use nonempty, single-line sample IDs without tabs; reserve an empty field for a missing sample")
        if sample_ids.isna().any():
            messages.append("Cells with missing sample IDs remain in the graph. Original count_nhoods assigns no sample count to them.")
    core.make_nhoods(data, neighbors_key=args.neighbors_key, prop=args.prop, seed=args.seed)
    cells = pd.DataFrame({"cell": data.obs_names})
    if args.sample_col:
        cells["sample"] = data.obs[args.sample_col].to_numpy()
    cells["nhood_ixs_random"] = data.obs["nhood_ixs_random"].to_numpy()
    cells["nhood_ixs_refined"] = data.obs["nhood_ixs_refined"].to_numpy()
    centers = data.obs.loc[data.obs["nhood_ixs_refined"] == 1]
    if centers.empty:
        raise ValueError("No refined neighborhoods. Check graph connectivity or increase --prop")
    neighborhoods = pd.DataFrame({"index_cell": centers.index, "kth_distance": centers["nhood_kth_distance"].to_numpy()})
    write_table(cells, "cells.tsv", missing="")
    write_table(neighborhoods, "neighborhoods.tsv")
    scipy.io.mmwrite("membership.mtx", data.obsm["nhoods"], field="integer", symmetry="general")
    info = dict(edition=args.edition, distribution_version=versions["milopy"], stage=args.stage, commit=commit,
                core_sha256=digest, python=platform.python_version(), versions=versions, warnings=messages,
                embedding=rep, neighbors_key=args.neighbors_key, prop=args.prop, seed=args.seed,
                n_cells=data.n_obs, n_neighborhoods=len(centers))
    if args.stage != "neighborhoods":
        core.count_nhoods(data, sample_col=args.sample_col)
        counted = data.uns["nhood_adata"]
        write_table(pd.DataFrame({"sample": counted.var_names}), "samples.tsv")
        scipy.io.mmwrite("counts.mtx", counted.X, field="integer", symmetry="general")
        info.update(sample_col=args.sample_col, n_samples=counted.n_vars)
    if args.stage == "da":
        subset = read_subset(args.subset_samples, counted.var_names) if args.subset_samples else None
        call_da(core, data, args, subset, messages)
        results = counted.obs
        write_table(results, "da.tsv")
        untested = int(results["PValue"].isna().sum())
        undefined = int(results["SpatialFDR"].isna().sum())
        if untested or undefined:
            messages.append("Original edgeR/milopy produced %d untested neighborhoods and %d undefined SpatialFDR values. Inspect sample coverage and kth distances." % (untested, undefined))
        info.update(design=args.design, model_contrasts=args.model_contrasts, n_subset_samples=len(subset) if subset is not None else None,
                    add_intercept=args.add_intercept == "true", n_tested=len(results)-untested, n_undefined_spatial_fdr=undefined)
    Path("runtime.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--edition", choices=PINS, required=True)
    parser.add_argument("--h5ad", required=True)
    parser.add_argument("--stage", choices=["neighborhoods","counts","da"], required=True)
    for name in ("sample-col","neighbors-key","design","model-contrasts","subset-samples"):
        parser.add_argument("--" + name)
    parser.add_argument("--prop", type=float, default=0.1)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--add-intercept", choices=["true","false"], default="true")
    try:
        run(parser.parse_args())
    except Unavailable as exc:
        print("SKIP3: " + str(exc).replace("\n", " "), file=sys.stderr)
        return 3
    except Exception as exc:
        print("FAIL2: " + type(exc).__name__ + ": " + str(exc).replace("\n", " ") +
              ". Inspect the saved graph, sample-level design and milopy.log.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
