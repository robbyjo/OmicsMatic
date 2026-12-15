# SPDX-License-Identifier: GPL-3.0-or-later
"""Make a deterministic synthetic cell graph and export its two coordinate systems."""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite
from scipy.spatial.distance import cdist


def add_graph(adata, folder, name, prefix, coordinates, representation, neighbors):
    distance = cdist(coordinates, coordinates)
    np.fill_diagonal(distance, np.inf)
    indices = np.argsort(distance, axis=1)[:, :neighbors]
    rows = np.repeat(np.arange(adata.n_obs), neighbors)
    cols = indices.ravel()
    values = distance[rows, cols]
    directed = sparse.csr_matrix((values, (rows, cols)), shape=distance.shape)
    weights = sparse.csr_matrix((np.exp(-values), (rows, cols)), shape=distance.shape)
    symmetric = weights.maximum(weights.T)
    adata.obsp[prefix + "connectivities"] = symmetric
    adata.obsp[prefix + "distances"] = directed
    adata.obsm[representation] = coordinates
    adata.uns[name] = {
        "params": {"use_rep": representation, "n_neighbors": neighbors},
        "connectivities_key": prefix + "connectivities",
        "distances_key": prefix + "distances",
    }
    mmwrite(str(folder / (prefix + "connectivities.mtx")), symmetric, symmetry="general")
    mmwrite(str(folder / (prefix + "distances.mtx")), directed, symmetry="general")
    frame = pd.DataFrame(coordinates, columns=["d1", "d2", "d3", "d4"])
    frame.insert(0, "cell", adata.obs_names)
    frame.to_csv(folder / (prefix + "coordinates.tsv"), sep="\t", index=False)


def main(folder):
    folder.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(7191)
    sample = np.arange(256) % 16
    condition = np.where(sample % 2 == 1, "case", "control")
    obs = pd.DataFrame({
        "sample": pd.Categorical(["sample%02d" % i for i in sample]),
        "condition": pd.Categorical(condition, categories=["control", "case"]),
        "age": ((sample // 2) % 5 + 30).astype(float),
    }, index=["cell%04d" % i for i in range(len(sample))])
    pca = rng.normal(size=(len(sample), 4))
    pca[:, 0] += (condition == "case") * 0.65
    pca[:, 2] += ((sample // 2) % 4) * 0.27
    latent = rng.normal(size=pca.shape)
    latent[:, 1] += (condition == "case") * 0.8
    # Two separated samples make some neighborhoods untestable in the subset fit.
    pca[sample >= 14, 0] += 16
    latent[sample >= 14, 3] += 16
    adata = ad.AnnData(X=sparse.csr_matrix(pca), obs=obs)
    add_graph(adata, folder, "neighbors", "", pca, "X_pca", 20)
    add_graph(adata, folder, "scvi", "scvi_", latent, "X_scvi", 20)
    obs.rename_axis("cell").to_csv(folder / "cells.tsv", sep="\t")
    pd.DataFrame({"sample": ["sample%02d" % i for i in range(12)]}).to_csv(
        folder / "subset.tsv", sep="\t", index=False)
    adata.write_h5ad(folder / "input.h5ad")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("new_directory", type=Path)
    main(parser.parse_args().new_directory)
