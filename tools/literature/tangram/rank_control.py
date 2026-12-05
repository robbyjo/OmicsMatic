"""Qualify the three facial notebooks' marker-ranking procedure on public benchmark expression."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import tangram as tg
import torch

from qualify import numeric


def original(work):
    torch.set_num_threads(1)
    ref = sc.read_h5ad(work / "cell-control/reference.h5ad")
    spatial = sc.read_h5ad(work / "cell-control/spatial.h5ad")
    label = "subclass_label"
    counts = ref.obs[label].value_counts()
    ref = ref[ref.obs[label].isin(counts[counts >= 3].index)].copy()
    dest = work / "rank-control"
    dest.mkdir()
    ref.write_h5ad(dest / "reference.h5ad")
    sc.tl.rank_genes_groups(ref, groupby=label, use_raw=False)
    names = pd.DataFrame(ref.uns["rank_genes_groups"]["names"]).iloc[:3, :]
    markers = list(np.unique(names.melt().value.values))
    tg.pp_adatas(ref, spatial, genes=markers)
    m = tg.map_cells_to_space(ref, spatial, mode="clusters", cluster_label=label, device="cpu",
                              num_epochs=50, random_state=42, density_prior="rna_count_based", verbose=False)
    tg.project_cell_annotations(m, spatial, annotation=label)
    m.write_h5ad(dest / "mapping.h5ad")
    spatial.obsm["tangram_ct_pred"].to_csv(dest / "cell-type-scores.tsv", sep="\t", index_label="spot_id")


def compare(work):
    direct = work / "rank-control"
    packaged = work / "packaged-ranked" / "results"
    a = sc.read_h5ad(direct / "mapping.h5ad")
    b = sc.read_h5ad(packaged / "mapping.h5ad")
    for lhs, rhs in [(a.obs_names, b.obs_names), (a.var_names, b.var_names),
                     (a.uns["train_genes_df"].index, b.uns["train_genes_df"].index)]:
        if not lhs.equals(rhs):
            raise ValueError("Ranked gene or mapping axes differ")
    scores = [pd.read_csv(d / "cell-type-scores.tsv", sep="\t", index_col=0) for d in (direct, packaged)]
    if not scores[0].index.equals(scores[1].index) or not scores[0].columns.equals(scores[1].columns):
        raise ValueError("Ranked-mode projection axes differ")
    return dict(runtime=json.loads((packaged / "runtime.json").read_text()),
                top_ranked_per_group=3, mapping=numeric(a.X, b.X), scores=numeric(*scores))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--out", type=Path, help="Compare the completed packaged result instead of preparing original results")
    args = p.parse_args()
    if args.out is None:
        original(args.work)
    else:
        result = compare(args.work)
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
