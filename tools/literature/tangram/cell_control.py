"""Prepare a held-out-gene test by evenly subsampling the original public mouse benchmark."""
import argparse
import json
from pathlib import Path

import numpy as np
import scanpy as sc
import tangram as tg
import torch


def main(work):
    torch.set_num_threads(1)
    ref_full = sc.read_h5ad(work / "public/test_ad_sc.h5ad")
    sp_full = sc.read_h5ad(work / "public/test_ad_sp.h5ad")
    ref = ref_full[np.linspace(0, ref_full.n_obs-1, 96, dtype=int)].copy()
    sp = sp_full[np.linspace(0, sp_full.n_obs-1, 80, dtype=int)].copy()
    expressed = [g for g in sp.var_names if g in ref.var_names and ref[:, g].X.sum() > 0 and sp[:, g].X.sum() > 0]
    chosen = expressed[::3]
    holdout = chosen[1::2]
    markers = chosen[::2]
    ref = ref[:, chosen].copy()
    sp = sp[:, chosen].copy()
    out = work / "cell-control"
    out.mkdir()
    ref.write_h5ad(out / "reference.h5ad")
    sp.write_h5ad(out / "spatial.h5ad")
    (out / "markers.txt").write_text("\n".join(markers) + "\n")
    tg.pp_adatas(ref, sp, genes=markers)
    mapping = tg.map_cells_to_space(ref, sp, mode="cells", device="cpu", density_prior="uniform",
                                    num_epochs=50, random_state=42, verbose=False)
    tg.project_cell_annotations(mapping, sp, annotation="subclass_label")
    projection = tg.project_genes(mapping, ref)
    if any(g not in projection.var_names or projection.var.loc[g, "is_training"] for g in holdout):
        raise ValueError("Held-out gene membership changed")
    mapping.write_h5ad(out / "mapping.h5ad")
    sp.obsm["tangram_ct_pred"].to_csv(out / "cell-type-scores.tsv", sep="\t", index_label="spot_id")
    projection.write_h5ad(out / "gene-expression.h5ad")
    (out / "ORIGINAL.json").write_text(json.dumps(dict(reference_cells=ref.n_obs, spatial_locations=sp.n_obs,
        selected_genes=len(chosen), training_genes=len(markers), held_out_genes=len(holdout)), indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    main(parser.parse_args().work)
