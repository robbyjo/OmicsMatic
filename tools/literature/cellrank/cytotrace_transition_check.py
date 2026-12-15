"""Compare graph transitions and ordered scores against direct CellRank on a prepared H5AD.

Run with the chosen CellRank Python. Subcommands produce a reference, run a JAR against
that reference, or make a synthetic tie-order fixture. All output directories must be new.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import anndata
import cellrank
import numpy as np
from scipy import sparse

from original_compare import compare


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(8 * 1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8")


def direct(args):
    from importlib import metadata

    if cellrank.__version__ != args.version or metadata.version("cellrank") != args.version:
        raise ValueError(f"Run with the requested CellRank {args.version} environment.")
    data = anndata.read_h5ad(args.input)
    args.out.mkdir(parents=True)
    kernel = cellrank.kernels.CytoTRACEKernel(data)
    if args.layer == "Ms":
        kernel.compute_cytotrace()
    else:
        kernel.compute_cytotrace(layer=args.layer)
    if args.scheme == "hard":
        kernel.compute_transition_matrix()
    else:
        kernel.compute_transition_matrix(threshold_scheme="soft", nu=0.5)
    transition = kernel.transition_matrix.tocsr()
    transition.eliminate_zeros()
    sparse.save_npz(args.out / "transition.npz", transition)
    np.savez_compressed(args.out / "axes.npz", cells=np.asarray(data.obs_names, dtype=str),
                        genes=np.asarray(data.var_names, dtype=str))
    np.savez_compressed(args.out / "cytotrace.npz", counts=data.obs.ct_num_exp_genes.to_numpy(),
                        score=data.obs.ct_score.to_numpy(), pseudotime=data.obs.ct_pseudotime.to_numpy(),
                        corr=data.var.ct_gene_corr.to_numpy(), selected=data.var.ct_correlates.to_numpy())
    support = data.obsp["connectivities"].tocsr()
    save(args.out / "direct.json", {
        "cellrank": args.version, "numpy": np.__version__, "scheme": args.scheme, "layer": args.layer,
        "input_sha256": digest(args.input), "cells": data.n_obs, "genes": data.n_vars,
        "connectivity_edges": int(support.nnz), "transition_edges": int(transition.nnz),
        "max_row_sum_error": float(np.max(np.abs(np.asarray(transition.sum(axis=1)).ravel() - 1))),
        "max_pseudotime_complement_error": float(np.max(np.abs(data.obs.ct_pseudotime + data.obs.ct_score - 1))),
    })


def verify(args):
    ref = json.loads((args.reference / "direct.json").read_text())
    if ref["input_sha256"] != digest(args.input):
        raise ValueError("Reference and test must use the same H5AD.")
    args.out.mkdir(parents=True)
    command = [str(args.java), "-Xmx" + args.heap, "-jar", str(args.jar), "cellrank", args.operation,
               "--input", str(args.input.resolve()), "--transition", "true", "--threshold-scheme", ref["scheme"],
               "--out", str((args.out / "result").resolve()), "--no-config", "--no-log"]
    if ref.get("layer", "Ms") != "Ms":
        command.extend(["--layer", ref["layer"]])
    if args.operation == "cytotrace-original":
        command.extend(["--python", sys.executable, "--expected-version", ref["cellrank"]])
    with (args.out / "cli.log").open("w", encoding="utf8") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    report = compare(args.reference, args.out / "result")
    report.update(operation=args.operation, scheme=ref["scheme"], cellrank=ref["cellrank"],
                  input_sha256=ref["input_sha256"], jar_sha256=digest(args.jar))
    report["layer"] = ref.get("layer", "Ms")
    score_limit = 1e-5 if args.operation == "cytotrace" else 1e-7
    report["pass"] = (report["max_abs_score"] <= score_limit and report["max_abs_corr"] <= score_limit
                      and report["max_abs_pseudotime"] <= score_limit
                      and report["sparse_support_changes"] == 0 and report["max_abs_transition"] <= 1e-6)
    save(args.out / "comparison.json", report)
    if not report["pass"]:
        raise ValueError("Parity mismatch. Inspect comparison.json.")


def tie_fixture(args):
    args.out.mkdir(parents=True)
    rng = np.random.RandomState(20261215)
    n, p = 48, 240
    rates = np.linspace(0.04, 1.8, n)[:, None] * np.linspace(0.55, 1.5, p)
    counts = sparse.csr_matrix(rng.poisson(rates).astype(np.float32))
    data = anndata.AnnData(counts)
    moments = counts.astype(args.moment_dtype)
    if args.moment_storage == "dense":
        moments = moments.toarray()
    elif args.moment_storage == "csc":
        moments = moments.tocsc()
    data.layers["Ms"] = moments
    indices = []
    weights = []
    for i in range(n):
        # Symmetric values across paired endpoints. Half the rows have only equal ties.
        neighbors = [j for j in range(n) if 0 < min((i - j) % n, (j - i) % n) <= 10]
        neighbors = np.asarray(neighbors)[rng.permutation(len(neighbors))]
        indices.extend(neighbors)
        weights.extend(0.5 if i % 2 and j % 2 else 1.0 for j in neighbors)
    graph = sparse.csr_matrix((np.asarray(weights), np.asarray(indices),
                               np.arange(0, n * 20 + 1, 20)), shape=(n, n))
    assert not graph.has_sorted_indices and (graph != graph.T).nnz == 0
    data.obsp["connectivities"] = graph
    data.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances",
                             "params": {"method": "umap", "n_neighbors": 20}}
    data.write_h5ad(args.out / "unsorted-ties.h5ad")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="command", required=True)
    ref = subs.add_parser("direct")
    ref.add_argument("--input", type=Path, required=True)
    ref.add_argument("--version", required=True)
    ref.add_argument("--layer", choices=("Ms", "X"), default="Ms")
    ref.add_argument("--scheme", choices=("hard", "soft"), required=True)
    test = subs.add_parser("verify")
    test.add_argument("--input", type=Path, required=True)
    test.add_argument("--jar", type=Path, required=True)
    test.add_argument("--java", default="java")
    test.add_argument("--heap", default="16g")
    test.add_argument("--reference", type=Path, required=True)
    test.add_argument("--operation", choices=("cytotrace", "cytotrace-original"), required=True)
    fixture = subs.add_parser("tie-fixture")
    fixture.add_argument("--moment-storage", choices=("dense", "csr", "csc"), default="csr")
    fixture.add_argument("--moment-dtype", choices=("float32", "float64", "int32"), default="float32")
    for process in (ref, test, fixture):
        process.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    {"direct": direct, "verify": verify, "tie-fixture": tie_fixture}[args.command](args)
