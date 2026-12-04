"""Check pair-specific transport against the liver workbooks' counts and Visium geometry."""
import argparse
import hashlib
import json
from pathlib import Path

import anndata
import numpy as np


def require(condition, message):
    if not condition:
        raise ValueError(message)


def summarize(source, inputs, runs):
    source_receipt = json.loads((source / "paper-maps.json").read_text())
    design = json.loads((inputs / "study-design.json").read_text())
    rows = []
    for name, sample in design["samples"].items():
        for radius in design["radii_in_neighbor_spacings"]:
            stem = name + "-radius-" + str(radius)
            run = runs / stem / "results"
            comparison = json.loads((runs / (stem + "-comparison.json")).read_text())
            require(comparison["coordinates_agreed"] and comparison["spots"] == sample["spots"] and
                    comparison["modeled_interactions"] == 1 and comparison["compared_matrices"] == 3,
                    "Incomplete released-pair comparison: " + stem)
            data = anndata.read_h5ad(run / "augmented.h5ad")
            require(data.var_names.tolist() == ["RSPO3", "LGR6"], "Unexpected expression inputs")
            source_values = data.X.toarray()
            coords = np.asarray(data.obsm["spatial"], dtype=float)
            mat = data.obsp["commot-liver-map-RSPO3-LGR6"].tocoo()
            positive = mat.data > 0
            i, j, weights = mat.row[positive], mat.col[positive], mat.data[positive]
            require(np.isfinite(mat.data).all() and np.all(mat.data >= 0) and len(weights) > 0,
                    "Unexpected transport weights")
            require(np.all(source_values[i, 0] > 0) and np.all(source_values[j, 1] > 0),
                    "Transport edge has an unexpressed ligand or receptor")
            dist = np.linalg.norm(coords[i] - coords[j], axis=1)
            require(np.max(dist) <= radius + 1e-10, "Transport exceeds the selected grid radius")
            totals = comparison["pathway_totals"]["RSPO3-LGR6-figure"]
            require(np.isclose(weights.sum(), totals["total_score"], atol=1e-9, rtol=1e-10),
                    "Pair transport mass differs from upstream pathway mass")
            rows.append(dict(sample=name, radius=radius, spots=int(data.n_obs), positive_directed_edges=len(i),
                             sending_spots=len(np.unique(i)), receiving_spots=len(np.unique(j)),
                             self_edges=int(np.count_nonzero(i == j)), total_transport=float(weights.sum()),
                             maximum_edge_distance=float(np.max(dist)),
                             max_absolute_transport_difference=comparison["max_absolute_transport_difference"],
                             max_absolute_marginal_difference=comparison["max_absolute_marginal_difference"],
                             comparison_sha256=hashlib.sha256((runs / (stem + "-comparison.json")).read_bytes()).hexdigest()))
    return dict(source=source_receipt, design=design, comparisons=rows,
                original_study_receiver_arrows="Extended Data Figure 5e gives a visual grid overlay. The workbook contains spot counts and coordinates, without a numerical receiver-vector field.",
                original_full_analysis="Requires the complete study matrices, original input scale, section coordinate measurement and distance threshold, and original interacting pairs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "inputs", "runs", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    result = summarize(args.source, args.inputs, args.runs)
    with args.out.open("x", encoding="utf8") as handle:
        handle.write(json.dumps(result, indent=2) + "\n")
