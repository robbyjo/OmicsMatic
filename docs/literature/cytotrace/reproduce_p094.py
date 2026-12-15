"""Recompute P094 scores from the authors' public human craniofacial expression atlas.

Use the tested CellRank 2.0.2 environment. The full-atlas comparison processes all
295,141 cells. Its two-pass moment calculation uses about 200 expression columns
for smoothing while ranking genes over the complete original feature axis.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path

import anndata as ad
import cellrank as cr
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv
from cellrank.kernels._cytotrace_kernel import CytoTRACEAggregation
from scipy.stats import pearsonr
from scvelo.preprocessing.utils import not_yet_normalized


ATLAS_SHA256 = "8f303ce22eae19ea3de7f6f489246485308a1983fa4c37509eab633f703d5edb"


def require_original_atlas(path):
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(2**20), b""):
            sha.update(block)
    if sha.hexdigest() != ATLAS_SHA256:
        raise ValueError("Input differs from the authors' RNA_embedding.h5ad")


def prepare_jaw_samples(path, out):
    require_original_atlas(path)
    atlas = ad.read_h5ad(path, backed="r")
    try:
        selected = np.flatnonzero(atlas.obs["Sample"].isin(["jaw_6", "jaw_10_5"]))
        panel = atlas[selected, :]
        counts = panel.obs["Sample"].value_counts()
        if (panel.shape != (1526, 21237) or counts["jaw_6"] != 1001
                or counts["jaw_10_5"] != 525 or not panel.obs["Origin"].eq("jaw").all()):
            raise ValueError("Expected two complete deposited jaw specimens")
        data = ad.AnnData(
            X=panel.X.copy(),
            obs=panel.obs.copy(),
            var=panel.var.copy(),
            obsm={key: panel.obsm[key].copy() for key in ["X_pca", "X_umap"]},
        )
        for key in ["pca", "log1p"]:
            if key in atlas.uns:
                data.uns[key] = copy.deepcopy(atlas.uns[key])
    finally:
        atlas.file.close()
    data.write_h5ad(out / "P094-jaw-two-samples-expression.h5ad", compression="gzip")
    sc.pp.neighbors(data)
    data.layers["spliced"] = data.X
    data.layers["unspliced"] = data.X
    scv.pp.moments(data)
    data.write_h5ad(out / "P094-jaw-two-samples-prepared.h5ad", compression="gzip")


def compare_cluster_means(path, out, save_cells):
    data = ad.read_h5ad(path)
    if not_yet_normalized(data.X):
        raise ValueError("This comparison requires the deposited transformed expression values")
    sc.pp.neighbors(data)
    kernel = cr.kernels.CytoTRACEKernel(data)

    # The X pass obtains upstream gene correlations and selection on all original
    # cells and genes. The X-based scores themselves are discarded.
    kernel.compute_cytotrace(layer="X")
    selected = np.flatnonzero(data.var["ct_correlates"].to_numpy())
    if len(selected) != 200:
        raise ValueError("Expected 200 positively correlated genes")
    subset = data[:, selected].copy()
    subset.layers["spliced"] = subset.X
    subset.layers["unspliced"] = subset.X
    if not_yet_normalized(subset.X):
        raise ValueError("scVelo would renormalize the selected expression columns")
    # The graph uses the same deposited PCA coordinates. Smoothing each gene is
    # independent of the other gene columns once that graph has been determined.
    scv.pp.moments(subset)
    local_kernel = cr.kernels.CytoTRACEKernel(subset)
    scores, selected_names = local_kernel._compute_score(
        data.var["ct_gene_corr"],
        layer="Ms",
        aggregation=CytoTRACEAggregation.MEAN,
        n_genes=200,
    )
    if set(selected_names) != set(data.var_names[selected]):
        raise ValueError("Dense moment aggregation selected a different feature set")
    # These two operations follow CellRank 2.0.2's float32 score normalization.
    scores -= scores.min()
    scores /= scores.max()

    groups = pd.DataFrame({
        "leiden": data.obs["leiden"].to_numpy(),
        "age": pd.to_numeric(data.obs["Age"]).to_numpy(),
        "ct_score": scores,
    }).groupby("leiden", observed=True).agg(
        n=("ct_score", "size"),
        mean_age=("age", "mean"),
        mean_ct_score=("ct_score", "mean"),
    )
    groups.index = groups.index.astype(int)
    groups.sort_index().to_csv(out / "cluster-means.tsv", sep="\t")
    r_value, p_value = pearsonr(groups["mean_age"], groups["mean_ct_score"])
    result = {
        "cells": data.n_obs, "genes": data.n_vars, "clusters": len(groups),
        "pearson_r": r_value, "two_sided_p": p_value,
        "figure_1f_r": -0.5867, "figure_1f_two_sided_p": 2.015e-6,
    }
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    if save_cells:
        np.savez_compressed(
            out / "cell-scores.npz",
            cell=np.asarray(data.obs_names, dtype=str),
            score=scores, pseudotime=1 - scores,
            gene_names=np.asarray(data.var_names, dtype=str),
            gene_corr=data.var["ct_gene_corr"].to_numpy(),
            correlates=data.var["ct_correlates"].to_numpy(),
            num_genes=data.obs["ct_num_exp_genes"].to_numpy(),
        )
    print(json.dumps(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["prepare-jaw", "cluster-age"])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--save-cell-scores", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False)
    if args.operation == "prepare-jaw":
        prepare_jaw_samples(args.input, args.out)
    else:
        compare_cluster_means(args.input, args.out, args.save_cell_scores)


if __name__ == "__main__":
    main()
