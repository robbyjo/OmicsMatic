"""Verify a packaged NS-Forest run against direct original outputs and its input H5AD."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def rows(file):
    with file.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def verify(data_path, direct, packaged):
    runtime = json.loads((packaged / "runtime.json").read_bytes())
    output = {}
    for filename in ("NSForest_markers.csv", "NSForest_supplementary.csv", "NSForest_results.csv"):
        actual = packaged / filename
        output[filename] = {"rows": len(rows(actual)), "sha256": digest(actual)}
        if direct is not None:
            upstream = direct / filename
            if not upstream.is_file() or upstream.read_bytes() != actual.read_bytes():
                raise ValueError(f"Original and packaged outputs differ in {filename}")
            output[filename]["separate_direct_run_byte_equal"] = True
    estimated = rows(packaged / "NSForest_results.csv")
    scores = {}
    for r in estimated:
        tp, fn, fp = (int(r[field]) for field in ("TP", "FN", "FP"))
        b2 = runtime["beta"] ** 2
        denom = (1 + b2) * tp + b2 * fn + fp
        score = (1 + b2) * tp / denom if denom else 0.0
        if not np.isclose(score, float(r["f_score"]), atol=1e-13, rtol=1e-13):
            raise ValueError("Direct confusion counts did not reproduce F-beta")
        scores[r["clusterName"]] = score
    details = {"input_cells": runtime["cells"], "input_features": runtime["features"],
               "source_trees": runtime["trees"], "source_engine": runtime["engine"],
               "completed_target_count": len(estimated), "scored_target_Fbeta": scores,
               "output_comparisons": output, "runtime_versions": runtime["packages"]}
    if not runtime["export_candidates"]:
        return details
    data = anndata.read_h5ad(data_path)
    with (packaged / "candidate-ranks.tsv").open(encoding="utf-8", newline="") as src:
        ranks = list(csv.DictReader(src, delimiter="\t"))
    included = list(dict.fromkeys(r["gene"] for r in ranks))
    source_expr = data[:, included].to_df()
    with gzip.open(packaged / "candidate-expression.tsv.gz", "rt", encoding="utf-8", newline="") as src:
        reader = csv.reader(src, delimiter="\t")
        if next(reader) != ["cell_id", "cluster", *included]:
            raise ValueError("Expression feature header differs from observed RF rank union")
        count = 0
        for count, line in enumerate(reader, start=1):
            i = count - 1
            if line[:2] != [data.obs_names[i], data.obs[runtime["cluster_column"]].iloc[i]]:
                raise ValueError("Different cell identity, ordering or cluster label")
            if not np.array_equal(np.asarray(line[2:], dtype=float), source_expr.iloc[i].to_numpy()):
                raise ValueError("A handed-off measurement differs from the source H5AD")
        if count != data.n_obs:
            raise ValueError("Incomplete per-cell exchange")
    source_expr["_original_cluster_"] = data.obs[runtime["cluster_column"]].astype("category")
    medians = source_expr.groupby("_original_cluster_").median()
    key = {(r["cluster"], r["gene"]): r for r in ranks}
    if len(key) != len(ranks):
        raise ValueError("Duplicate candidate per cluster")
    source_supp = rows((direct or packaged) / "NSForest_supplementary.csv")
    for row in source_supp:
        pair = key[(row["clusterName"], row["binary_genes"])]
        if not np.isclose(float(pair["importance"]), float(row["rf_feature_importance"]), rtol=1e-13, atol=1e-13):
            raise ValueError("RF importance differs from original supplementary results")
    positive_rows = 0
    for cluster in dict.fromkeys(r["cluster"] for r in ranks):
        items = [r for r in ranks if r["cluster"] == cluster]
        if [int(i["rank"]) for i in items] != list(range(1, len(items) + 1)):
            raise ValueError("RF ranks are not consecutive")
        values = {}
        for r in items:
            gene = r["gene"]
            if medians.loc[cluster, gene] > 0:
                values[gene] = sum(np.maximum(0, 1 - medians[gene] / medians.loc[cluster, gene])) / (len(medians) - 1)
            elif r["binary_rank"]:
                raise ValueError("A nonpositive gene unexpectedly has a binary rank")
        actual = [r["gene"] for r in sorted((r for r in items if r["binary_rank"]), key=lambda r: int(r["binary_rank"]))]
        if actual != list(pd.Series(values, dtype=float).sort_values(ascending=False).index):
            raise ValueError("Candidate binary order differs from independent median scores")
        positive_rows += len(actual)
    details["candidate_exchange"] = {"cells": data.n_obs, "union_genes": len(included), "rf_rank_rows": len(ranks),
                                     "expression_values_compared": data.n_obs * len(included),
                                     "expression_mismatches": 0, "positive_genes_with_exact_binary_ranks": positive_rows,
                                     "original_supplementary_importances_compared": len(source_supp)}
    return details


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("h5ad", "direct", "packaged"):
        p.add_argument(key, type=Path)
    p.epilog = "Use - for direct to verify the reported F-beta and exchange matrix without a separate forest fit."
    args = p.parse_args()
    print(json.dumps(verify(args.h5ad, None if str(args.direct) == "-" else args.direct, args.packaged), indent=2))
