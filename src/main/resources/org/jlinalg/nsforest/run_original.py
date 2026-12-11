"""Run a pinned original NS-Forest module and optionally export its candidate handoff."""
import argparse
import csv
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import sys


def diagnostic(message, code):
    line = ("SKIP3. " if code == 3 else "FAIL2. ") + message
    print(line, file=sys.stderr, flush=True)
    Path("diagnostic.txt").write_text(line + "\n", encoding="utf-8")
    return code


def read_targets(path, known):
    if path is None:
        return None
    with Path(path).open(encoding="utf-8-sig") as src:
        names = [line.rstrip("\n\r") for line in src]
    if not names or any(not name or name not in known for name in names) or len(set(names)) != len(names):
        raise ValueError("Supply one distinct, existing target cluster label per line in --clusters.")
    return names


def attach_candidate_observers(module, forest_rows, binary_orders):
    original_forest = module.myRandomForest
    original_evaluator = module.myDecisionTreeEvaluation

    def observe_forest(adata, dummies, cluster, trees, jobs, top):
        ranked = original_forest(adata, dummies, cluster, trees, jobs, top)
        forest_rows[cluster] = list(ranked.items())
        return ranked

    def observe_evaluation(adata, dummies, cluster, genes_eval, beta):
        # Both pinned authors' modules fully sort top_binary_genes before this
        # call. Capture that precise tie order, without repeating any model fit.
        series = sys._getframe(1).f_locals["top_binary_genes"]
        binary_orders[cluster] = {gene: i for i, gene in enumerate(series.index, start=1)}
        return original_evaluator(adata, dummies, cluster, genes_eval, beta)

    module.myRandomForest = observe_forest
    module.myDecisionTreeEvaluation = observe_evaluation


def write_candidates(adata, column, ranked, binary_orders, output):
    with (output / "candidate-ranks.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("cluster", "rank", "gene", "importance", "binary_rank"))
        for cluster, pairs in ranked.items():
            order = binary_orders.get(cluster, {})
            for i, (gene, score) in enumerate(pairs, start=1):
                writer.writerow((cluster, i, gene, format(score, ".17g"), order.get(gene, "")))
    genes = list(dict.fromkeys(gene for pairs in ranked.values() for gene, score in pairs))
    if not genes:
        raise ValueError("The original forest returned no candidates to export.")
    if any(g in ("cell_id", "cluster") for g in genes):
        raise ValueError("A ranked gene collides with a required exchange table label (cell_id or cluster).")
    expr = adata[:, genes].to_df()
    expr.insert(0, "cluster", adata.obs[column].astype(object))
    expr.insert(0, "cell_id", adata.obs_names)
    expr.to_csv(output / "candidate-expression.tsv.gz", sep="\t", index=False, float_format="%.17g",
                compression={"method": "gzip", "mtime": 0})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--engine", choices=("upstream", "study"), required=True)
    parser.add_argument("--cluster-column", required=True)
    parser.add_argument("--clusters")
    parser.add_argument("--trees", type=int)
    parser.add_argument("--jobs", type=int, default=-1)
    parser.add_argument("--beta", type=float, default=0.5)
    parser.add_argument("--top-genes", type=int, default=15)
    parser.add_argument("--binary-genes", type=int, default=10)
    parser.add_argument("--evaluate-genes", type=int, default=6)
    parser.add_argument("--export-candidates", action="store_true")
    opts = parser.parse_args()
    if not Path(opts.input).is_file() or (opts.clusters is not None and not Path(opts.clusters).is_file()):
        return diagnostic("Restore the requested H5AD matrix and target-cluster file before rerunning.", 3)
    try:
        import anndata
        import numpy as np
        import pandas as pd
        import scipy.sparse as sparse
        spec = importlib.util.spec_from_file_location("original_nsforest", Path("source.py"))
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    except (ImportError, OSError) as exc:
        return diagnostic(f"Install the compatible Python environment from UPSTREAM-ENVIRONMENT.lock and supply --python. {exc}", 3)
    trees = opts.trees if opts.trees is not None else (30000 if opts.engine == "study" else 1000)
    if min(trees, opts.top_genes, opts.binary_genes, opts.evaluate_genes) < 1 or opts.jobs == 0 or not np.isfinite(opts.beta) or opts.beta < 0:
        raise ValueError("Use positive tree and feature counts, a nonzero job count and a finite nonnegative beta.")
    adata = anndata.read_h5ad(opts.input)
    col = opts.cluster_column
    if col not in adata.obs or adata.n_obs < 2 or adata.n_vars < 1 or adata.X is None:
        raise ValueError("Supply a populated H5AD X matrix and a valid obs column containing target cluster labels.")
    if not adata.var_names.is_unique or not adata.obs_names.is_unique:
        raise ValueError("Use unambiguous gene and cell identifiers in the H5AD.")
    lab = adata.obs[col]
    if lab.isna().any() or not all(isinstance(v, str) and v for v in lab.unique()) or lab.nunique() < 2:
        raise ValueError("Original one-versus-all training requires at least two nonempty string cluster labels and no missing labels.")
    if pd.api.types.is_categorical_dtype(lab) and any(x not in set(lab.unique()) for x in lab.cat.categories):
        raise ValueError("Remove unobserved cluster categories from the H5AD before training.")
    names = list(adata.obs_names) + list(adata.var_names) + list(lab.unique())
    if any(any(c in name for c in "\t\r\n") for name in names):
        raise ValueError("Cell IDs, genes and cluster labels must each fit in a single TSV field.")
    if any("&" in g for g in adata.var_names):
        raise ValueError("The original marker-combination code reserves '&' as a gene-name separator.")
    values = adata.X.data if sparse.issparse(adata.X) else np.asarray(adata.X).reshape(-1)
    if not np.issubdtype(values.dtype, np.number) or any(not np.isfinite(values[i:i+1000000]).all() for i in range(0,len(values),1000000)):
        raise ValueError("Supply finite numeric expression values in X.")
    labels = list(lab.astype("category").cat.categories)
    subset = read_targets(opts.clusters, set(labels))
    targets = labels if subset is None else subset
    out = Path("results")
    out.mkdir()
    packages = {name: importlib.metadata.version(name) for name in ("scanpy", "anndata", "scikit-learn", "numpy", "scipy", "pandas", "h5py", "tqdm")}
    runtime = {"engine": opts.engine, "python": sys.version.split()[0], "packages": packages,
               "cluster_column": col, "cells": adata.n_obs, "features": adata.n_vars, "observed_clusters": len(labels),
               "target_count": len(targets), "trees": trees, "jobs": opts.jobs, "beta": opts.beta,
               "top_genes": opts.top_genes, "binary_genes": opts.binary_genes, "evaluate_genes": opts.evaluate_genes,
               "original_forest_random_state": 123456, "export_candidates":opts.export_candidates}
    (out / "runtime.json").write_text(json.dumps(runtime, indent=2) + "\n", encoding="utf-8")
    ranked = {}
    binary_orders = {}
    if opts.export_candidates:
        attach_candidate_observers(module, ranked, binary_orders)
    result = module.NSForest(adata, cluster_header=col, cluster_list=subset, n_trees=trees, n_jobs=opts.jobs,
                             beta=opts.beta, n_top_genes=opts.top_genes, n_binary_genes=opts.binary_genes,
                             n_genes_eval=opts.evaluate_genes, output_folder=str(out) + os.sep)
    completed = set() if result.empty else set(result["clusterName"])
    skipped = [target for target in targets if target not in completed]
    if not result.empty:
        result.to_csv(out / "NSForest_results.csv", index=False)
    if opts.export_candidates:
        write_candidates(adata, col, ranked, binary_orders, out)
    with (out / "cluster-status.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("cluster", "status"))
        writer.writerows((cluster, "completed" if cluster in completed else "skipped-no-positive-top-gene") for cluster in targets)
    status = "completed" if not skipped else ("completed-with-skips" if completed else "completed-no-result")
    (out / "status.tsv").write_text("operation\tstatus\texit_code\noriginal\t" + status + "\t0\n", encoding="utf-8")
    if skipped:
        msg = f"The original forest skipped {len(skipped)} target(s) with no positive-median top-ranked gene. Inspect cluster-status.tsv and the RNA expression layer; the authors suggest increasing --top-genes."
        (out / "WARNINGS.md").write_text("# Original NS-Forest target clusters skipped\n\n" + msg + "\n", encoding="utf-8")
        print("WARNING. " + msg, file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        sys.exit(diagnostic(f"{exc} Check original.log, the H5AD labels and the recorded runtime versions before retrying.", 2))
