# SPDX-License-Identifier: GPL-3.0-or-later
"""Run an installed, version-checked CellRank kernel on a prepared H5AD."""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
import tempfile
import warnings
from pathlib import Path


class Unavailable(Exception):
    """A local runtime or requested scientific input is unavailable."""


def fingerprint(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_rows(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(columns)
        out.writerows(rows)


def check_names(index, label):
    if not index.is_unique or any(not str(i) or any(ord(c) < 32 for c in str(i)) for i in index):
        raise ValueError("Supply unique, nonempty " + label + " identifiers without control characters.")


def emit_number(value):
    return "NA" if math.isnan(value) else format(float(value), ".17g")


def choice(value):
    return value == "true"


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=("velocity", "cytotrace"))
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--expected-version", default="2.0.2")
    p.add_argument("--graph", default="connectivities")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--attr", choices=("layers", "obsm"), default="layers")
    p.add_argument("--xkey", default="Ms")
    p.add_argument("--vkey", default="velocity")
    p.add_argument("--similarity", choices=("correlation", "cosine", "dot_product"), default="correlation")
    p.add_argument("--softmax-scale", type=float)
    p.add_argument("--model", choices=("deterministic", "stochastic", "monte_carlo"), default="deterministic")
    p.add_argument("--n-samples", type=int, default=1000)
    p.add_argument("--seed", type=int)
    p.add_argument("--layer", default="Ms")
    p.add_argument("--n-genes", type=int, default=200)
    p.add_argument("--aggregation", choices=("mean", "median", "gmean", "hmean"), default="mean")
    p.add_argument("--use-raw", choices=("true", "false"), default="false")
    p.add_argument("--transition", choices=("true", "false"), default="false")
    p.add_argument("--threshold-scheme", choices=("hard", "soft"), default="hard")
    p.add_argument("--frac-to-keep", type=float, default=0.3)
    p.add_argument("--b", type=float, default=10)
    p.add_argument("--nu", type=float, default=0.5)
    return p


def run(args):
    if not args.input.is_file():
        raise Unavailable("Restore the prepared, local H5AD input.")
    if not args.out.is_dir() or any((args.out / n).exists() for n in ("cells.tsv", "genes.tsv", "transition.mtx", "runtime.json")):
        raise ValueError("Supply an existing staging directory without CellRank outputs.")
    if args.jobs < 1 or args.n_samples < 1 or args.n_genes < 1:
        raise ValueError("Use positive job, Monte Carlo sample and gene counts.")
    if args.softmax_scale is not None and (not math.isfinite(args.softmax_scale) or args.softmax_scale <= 0):
        raise ValueError("Supply a finite positive softmax scale or omit it for upstream estimation.")
    if args.seed is not None and not 0 <= args.seed <= 2**32 - 1:
        raise ValueError("Seed must be an unsigned 32-bit integer.")
    if not 0 <= args.frac_to_keep <= 1 or not all(math.isfinite(x) and x > 0 for x in (args.b, args.nu)):
        raise ValueError("Check the retained fraction and the positive soft-threshold parameters.")
    for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"
    try:
        from importlib.metadata import version, PackageNotFoundError
        try:
            release = version("cellrank")
        except PackageNotFoundError as e:
            raise Unavailable("Install CellRank in the selected Python environment.") from e
        if release != args.expected_version or release.split(".")[0] != "2":
            raise Unavailable("Select an installed CellRank 2.x Python matching the expected version. Found " + release)
        if args.operation == "velocity" and args.model == "stochastic":
            import jax  # CellRank's Hessian-based stochastic model requires the optional CPU JAX runtime.
        import anndata
        import numpy as np
        import scipy.sparse as sp
        from scipy.io import mmwrite
        from cellrank.kernels import VelocityKernel, CytoTRACEKernel
    except (ImportError, OSError) as e:
        raise Unavailable("Restore CellRank and its CPU Python dependencies: " + str(e)) from e

    input_sha = fingerprint(args.input)
    ad = anndata.read_h5ad(args.input)
    if ad.n_obs < 2 or ad.n_vars < 1:
        raise ValueError("Supply at least two cells and one measured variable.")
    check_names(ad.obs_names, "cell")
    check_names(ad.var_names, "gene")
    if args.graph not in ad.obsp:
        raise Unavailable("Prepare the requested neighbor connectivity matrix in obsp[" + repr(args.graph) + "].")
    graph = sp.csr_matrix(ad.obsp[args.graph])
    if graph.shape != (ad.n_obs, ad.n_obs) or not graph.nnz or np.any(graph.data < 0) or not np.isfinite(graph.data).all():
        raise ValueError("Provide a nonempty, finite, nonnegative square neighbor connectivity matrix.")
    # scVelo computes moments from the standard slot even if VelocityKernel gets
    # a named connectivity. Both consumers must see the caller's selected graph.
    ad.obsp["connectivities"] = graph
    neighbors = dict(ad.uns.get("neighbors", {}))
    neighbors["connectivities_key"] = "connectivities"
    ad.uns["neighbors"] = neighbors
    common = dict(operation=args.operation, cellrank_version=release, input_sha256=input_sha,
                  cells=ad.n_obs, genes=ad.n_vars, graph=args.graph, graph_nnz=graph.nnz,
                  transition_rows=0, transition_cols=0, transition_nnz=0,
                  dependencies={n: version(n) for n in ("anndata", "scanpy", "scvelo", "scipy", "numpy", "pandas")},
                  warnings=[])
    with tempfile.TemporaryDirectory(prefix="cellrank-", dir=args.out) as tmp:
        out = Path(tmp)
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always", RuntimeWarning)
            if args.operation == "velocity":
                slot = getattr(ad, args.attr)
                for key in (args.xkey, args.vkey):
                    if key != "X" and key not in slot:
                        raise Unavailable("Prepare the requested representation in " + args.attr + "[" + repr(key) + "].")
                x = ad.X if args.xkey == "X" else slot[args.xkey]
                v = ad.X if args.vkey == "X" else slot[args.vkey]
                if x.shape != v.shape or len(x.shape) != 2:
                    raise ValueError("State and displacement representations must have the same cell-by-feature shape.")
                kernel = VelocityKernel(ad, attr=args.attr, xkey=args.xkey, vkey=args.vkey)
                kernel.compute_transition_matrix(model=args.model, similarity=args.similarity,
                                                 softmax_scale=args.softmax_scale, n_samples=args.n_samples,
                                                 seed=args.seed, n_jobs=args.jobs, show_progress_bar=False)
                fitted_scale = kernel.params.get("softmax_scale")
                common.update(attr=args.attr, xkey=args.xkey, vkey=args.vkey, model=args.model,
                              similarity=args.similarity, requested_softmax_scale=args.softmax_scale,
                              fitted_softmax_scale=None if fitted_scale is None else float(fitted_scale),
                              representation_dimensions=x.shape[1], seed=args.seed, n_samples=args.n_samples)
                write_rows(out / "cells.tsv", ["cell_id"], ((name,) for name in ad.obs_names))
            else:
                if args.layer != "X" and args.layer not in ad.layers:
                    raise Unavailable("Prepare the requested expression aggregation layer " + repr(args.layer) + " or select X.")
                if choice(args.use_raw) and ad.raw is None:
                    raise Unavailable("Supply adata.raw for --use-raw true, or explicitly select false.")
                kernel = CytoTRACEKernel(ad)
                kernel.compute_cytotrace(layer=args.layer, aggregation=args.aggregation,
                                         use_raw=choice(args.use_raw), n_genes=args.n_genes)
                score = ad.obs["ct_score"].to_numpy()
                pseudotime = ad.obs["ct_pseudotime"].to_numpy()
                if not np.isfinite(score).all() or not np.isfinite(pseudotime).all():
                    raise ValueError("Original CytoTRACE returned undefined cell scores. Check expression variation and selected genes.")
                keys = ["ct_num_exp_genes", "ct_score", "ct_pseudotime"]
                genes = ad.var["ct_gene_corr"].to_numpy()
                selected = ad.var["ct_correlates"].to_numpy(dtype=bool)
                if np.isinf(genes).any() or not np.isfinite(genes[selected]).all():
                    raise ValueError("Original CytoTRACE returned invalid selected gene correlations.")
                write_rows(out / "cells.tsv", ["cell_id", *keys],
                           zip(ad.obs_names, ad.obs[keys[0]].astype(int), map(emit_number, score), map(emit_number, pseudotime)))
                write_rows(out / "genes.tsv", ["gene_id", "ct_gene_corr", "ct_correlates"],
                           zip(ad.var_names, map(emit_number, genes), ("true" if b else "false" for b in selected)))
                common.update(layer=args.layer, aggregation=args.aggregation, use_raw=choice(args.use_raw),
                              requested_genes=args.n_genes, selected_genes=int(selected.sum()),
                              undefined_gene_correlations=int(np.isnan(genes).sum()))
                if common["undefined_gene_correlations"]:
                    common["warnings"].append("Undefined original gene correlations are retained as NA.")
                if choice(args.transition):
                    kernel.compute_transition_matrix(threshold_scheme=args.threshold_scheme, frac_to_keep=args.frac_to_keep,
                                                     b=args.b, nu=args.nu, n_jobs=args.jobs, show_progress_bar=False)
                    common.update(threshold_scheme=args.threshold_scheme, frac_to_keep=args.frac_to_keep, b=args.b, nu=args.nu)
            if args.operation == "velocity" or choice(args.transition):
                matrix = sp.csr_matrix(kernel.transition_matrix)
                sums = np.asarray(matrix.sum(axis=1)).ravel()
                if matrix.shape != graph.shape or matrix.data.size == 0 or not np.isfinite(matrix.data).all() or np.any(matrix.data < 0) or not np.allclose(sums, 1.0, rtol=1e-7, atol=1e-8):
                    raise ValueError("Original kernel returned invalid transition probabilities. Check graph connectivity, state and displacement variation.")
                matrix.eliminate_zeros()
                mmwrite(str(out / "transition.mtx"), matrix, field="real", precision=17, symmetry="general")
                common.update(transition_rows=matrix.shape[0], transition_cols=matrix.shape[1],
                              transition_nnz=matrix.nnz, max_row_sum_error=float(np.max(np.abs(sums - 1))))
            for warning in notes:
                message = str(warning.message)
                if warning.category in (UserWarning, RuntimeWarning) and message not in common["warnings"]:
                    common["warnings"].append(message)
        if fingerprint(args.input) != input_sha:
            raise ValueError("The input H5AD changed during the fit. Restore stable input and retry.")
        common["output_sha256"] = {p.name: fingerprint(p) for p in sorted(out.iterdir())}
        (out / "runtime.json").write_text(json.dumps(common, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        for path in out.iterdir():
            path.replace(args.out / path.name)


if __name__ == "__main__":
    try:
        run(parser().parse_args())
    except Unavailable as error:
        print("SKIP3. " + str(error), file=sys.stderr)
        sys.exit(3)
    except Exception as error:
        print("FAIL2. " + str(error), file=sys.stderr)
        sys.exit(2)
