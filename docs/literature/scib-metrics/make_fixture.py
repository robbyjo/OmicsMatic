# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate two integrated embeddings, batch labels, and a matched duplicate-coordinate control."""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


def main(folder):
    folder.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(12033)
    n = 384
    batch_codes = np.arange(n) % 3
    labels = np.array(["L%d" % i for i in (np.arange(n) // 3) % 3], dtype=object)
    labels[(np.arange(n) % 6 == 0) & (batch_codes == 0)] = "isolated"
    centers = rng.normal(size=(4, 8))
    levels = pd.Categorical(labels)
    biology = centers[levels.codes] + rng.normal(scale=0.8, size=(n, 8))
    batch_offset = rng.normal(size=(3, 8))[batch_codes]
    baseline = biology + batch_offset
    improved = biology + 0.12 * batch_offset + rng.normal(scale=0.15, size=biology.shape)
    ids = ["cell%04d" % i for i in range(n)]
    obs = pd.DataFrame({"batch": ["batch%d" % i for i in batch_codes], "label": labels}, index=ids)
    matrix = (baseline @ rng.normal(size=(8, 18)) + rng.normal(size=(n, 18))).astype("float32")
    data = ad.AnnData(X=matrix, obs=obs.copy(), dtype=matrix.dtype)
    data.obsm["baseline"] = baseline.astype("float32")
    data.obsm["integrated"] = improved.astype("float32")
    data.write_h5ad(folder / "control.h5ad")
    # The duplicate groups overlap across methods only through their shared observation axis.
    data.obsm["baseline"][20] = data.obsm["baseline"][19]
    data.obsm["integrated"][31] = data.obsm["integrated"][30]
    data.write_h5ad(folder / "duplicates.h5ad")
    obs.rename_axis("cell").to_csv(folder / "metadata.tsv", sep="\t")
    for key, x in (("pre",baseline),("post",improved)):
        table = pd.DataFrame(x.astype("float32"), index=ids, columns=["d%d" % i for i in range(x.shape[1])])
        table.rename_axis("cell").to_csv(folder / (key + ".tsv"), sep="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory)
