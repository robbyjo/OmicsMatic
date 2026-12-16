# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent R046 direct-provider fixture. Run from a new, empty directory."""
import itertools
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLBACKEND="Agg")
import anndata as ad
import liana as li
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix

def generate():
    from liana.resource import select_resource
    rng = np.random.default_rng(37)
    resource = select_resource("consensus").sample(n=80, random_state=24)
    genes = sorted({g for pair in resource.values for entity in pair for g in entity.split("_")})
    rows = []
    mat = []
    for j, label in enumerate(["Mucous_gland_neck", "Epithelial_stem", "A", "B", "C", "D", "E", "F"]):
        rates = rng.uniform(0.5, 6.5, size=len(genes))
        rates[j::6] = 0
        for donor, condition, n in [("d1", "healthy", 57), ("d1", "disease", 9), ("d2", "healthy", 12)]:
            for _ in range(n):
                rows.append((donor, condition, label, str(len(rows))))
                mat.append(rng.poisson(rates))
    meta = pd.DataFrame(rows, columns=["donorID_unified", "disease_simple", "level_3_annot", "sampleID"],
                        index=["cell" + str(i) for i in range(len(rows))])
    x = csr_matrix(np.asarray(mat, dtype=np.float32))
    a = ad.AnnData(x * 0, obs=meta, var=pd.DataFrame(index=genes), layers={"raw": x})
    a.write_h5ad("counts.h5ad")

def compare():
    a = sc.read_h5ad("counts.h5ad")
    key = "level_3_annot"
    groups = a.obs[key].unique()
    pairs = pd.DataFrame(itertools.product(groups, groups), columns=["source", "target"])
    pairs = pairs[(pairs.source == "Mucous_gland_neck") |
                  pairs.target.isin(["Mucous_gland_neck", "Epithelial_stem"])]
    a.obs["donor_disease"] = a.obs.donorID_unified.astype(str) + "&" + a.obs.disease_simple.astype(str)
    rng = np.random.default_rng(1337)
    selected = []
    counts = a.obs.groupby([key, "donor_disease"], observed=False).sampleID.count().reset_index()
    for group, sample in counts[[key, "donor_disease"]].values:
        cells = a.obs.index[(a.obs[key] == group) & (a.obs.donor_disease == sample)]
        selected.extend(rng.choice(cells, size=50, replace=False) if len(cells) > 50 else cells)
    b = a[a.obs.index.isin(selected)].copy()
    pd.Series(b.obs_names, name="cell").to_csv("cells.tsv", sep="\t", index=False)
    b.X = b.layers["raw"].copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    li.mt.rank_aggregate(b, groupby=key, groupby_pairs=pairs, use_raw=False, n_perms=1000,
                         expr_prop=0.05, n_jobs=1, return_all_lrs=False)
    tab = b.uns["liana_res"].copy()
    print(tab.dtypes)
    tab.to_csv("interactions.tsv", sep="\t", index=False, float_format="%.17g")
    tab["ct"] = tab.source + "&" + tab.target
    tab["lr"] = tab.ligand_complex + "&" + tab.receptor_complex
    matrix = tab.pivot(index="ct", columns="lr", values="lr_means").fillna(0)
    matrix.to_csv("matrix.tsv", sep="\t", float_format="%.17g")
    print(tab.shape, matrix.shape, matrix.values.dtype)
    W, H, errors, rank = li.multi.nmf(df=matrix, k_range=range(1, 41), max_iter=1000, random_state=1337)
    assert rank is not None
    print(rank, W.shape, H.shape)
    names = ["Factor" + str(i + 1) for i in range(rank)]
    for array, index, path in [(W, matrix.index, "factor_scores.tsv"), (H, matrix.columns, "factor_loadings.tsv")]:
        pd.DataFrame(array, index=index, columns=names).to_csv(path, sep="\t", float_format="%.17g")
    errors.to_csv("errors.tsv", sep="\t", index=False, float_format="%.17g")

if __name__ == "__main__":
    generate()
    compare()
