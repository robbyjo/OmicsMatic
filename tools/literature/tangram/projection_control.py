"""Train a small constrained mapping on the published Tangram mouse control for a projection comparison."""
import argparse
import importlib.metadata
import json
from pathlib import Path

import anndata
import numpy as np
import tangram as tg
import torch

from compare_projection import digest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("public_inputs", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    if args.out.exists():
        p.error("Choose a fresh output directory.")
    if importlib.metadata.version("tangram-sc") != "1.0.3":
        p.error("A Tangram 1.0.3 runtime is required.")
    torch.set_num_threads(1)
    sc_path = args.public_inputs / "test_ad_sc.h5ad"
    sp_path = args.public_inputs / "test_ad_sp.h5ad"
    ref = anndata.read_h5ad(sc_path)
    spatial = anndata.read_h5ad(sp_path)
    if ref.shape != (26431, 249) or spatial.shape != (9852, 249):
        raise ValueError("Unexpected public mouse control dimensions.")
    indices = np.linspace(0, ref.n_obs - 1, 144, dtype=int)
    ref = ref[indices].copy()
    nonempty = np.flatnonzero(np.asarray(spatial.X.sum(axis=1)).ravel() > 0)
    spot_indices = nonempty[np.linspace(0, len(nonempty) - 1, 64, dtype=int)]
    spatial = spatial[spot_indices].copy()
    tg.pp_adatas(ref, spatial)
    mapping = tg.map_cells_to_space(ref, spatial, mode="constrained", target_count=72,
            lambda_f_reg=1, lambda_count=1, density_prior="rna_count_based", lambda_d=1,
            num_epochs=25, device="cpu", random_state=42, verbose=False)
    args.out.mkdir(parents=True)
    map_file = args.out / "mapping.h5ad"
    spatial_file = args.out / "spatial.h5ad"
    mapping.write_h5ad(map_file)
    spatial.write_h5ad(spatial_file)
    annotation = "subclass_label"
    expected = None
    thresholds = {}
    for threshold in (0.0, 0.5, 1.0):
        tg.project_cell_annotations(mapping, spatial, annotation=annotation, threshold=threshold)
        scores = spatial.obsm["tangram_ct_pred"]
        if expected is None:
            expected = scores.copy()
        elif not expected.equals(scores):
            raise ValueError("Threshold changed the original Tangram 1.0.3 projection.")
        thresholds[str(threshold)] = int(np.sum(mapping.obs["F_out"] > threshold))
    if not 0 < thresholds["0.5"] < len(mapping.obs):
        raise ValueError("The control does not distinguish both sides of the filter threshold.")
    scores_file = args.out / "original-scores.tsv"
    expected.to_csv(scores_file, sep="\t", index_label="spot_id")
    report = dict(input_single_cell_sha256=digest(sc_path), input_spatial_sha256=digest(sp_path),
                  mapping_sha256=digest(map_file), spatial_subset_sha256=digest(spatial_file),
                  original_scores_sha256=digest(scores_file), source_cells=26431, source_spots=9852,
                  mapping_shape=list(mapping.shape), projected_annotation=annotation, projected_labels=len(expected.columns),
                  mode="constrained", seed=42, epochs=25, target_count=72,
                  cells_above_threshold=thresholds, original_scores_identical_at_all_three_thresholds=True)
    (args.out / "ORIGINAL.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
