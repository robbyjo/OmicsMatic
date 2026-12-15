# SPDX-License-Identifier: GPL-3.0-or-later
"""Call the selected unmodified milopy module on four fully specified synthetic designs."""
import argparse
from pathlib import Path

import anndata as ad
import milopy
import pandas as pd
from milopy import core
from scipy.io import mmwrite


def run(folder, name, key, prop, seed, design=None, contrast=None):
    data = ad.read_h5ad(folder / "input.h5ad")
    dest = folder / ("reference-" + milopy.__version__ + "-" + name)
    dest.mkdir()
    core.make_nhoods(data, neighbors_key=key, prop=prop, seed=seed)
    core.count_nhoods(data, sample_col="sample")
    counts = data.uns["nhood_adata"]
    mmwrite(str(dest / "membership.mtx"), data.obsm["nhoods"], field="integer", symmetry="general")
    mmwrite(str(dest / "counts.mtx"), counts.X, field="integer", symmetry="general")
    cells = data.obs[["sample", "nhood_ixs_random", "nhood_ixs_refined"]].rename_axis("cell")
    cells.to_csv(dest / "cells.tsv", sep="\t")
    counts.obs.to_csv(dest / "neighborhoods.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": counts.var_names}).to_csv(dest / "samples.tsv", sep="\t", index=False)
    if design:
        subset = pd.read_csv(folder / "subset.tsv", sep="\t")["sample"].tolist() if contrast else None
        core.DA_nhoods(data, design=design, model_contrasts=contrast, subset_samples=subset)
        counts.obs.to_csv(dest / "da.tsv", sep="\t", na_rep="NA", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    run(args.data, "default", None, 0.1, 42)
    run(args.data, "named", "scvi", 0.31, 73)
    run(args.data, "base-da", None, 0.35, 42, design="~ condition")
    run(args.data, "contrast", "scvi", 0.25, 73, design="~ condition + age",
        contrast="conditioncase-conditioncontrol")
