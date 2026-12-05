"""Direct Tangram 1.0.3 fit and verification for the P094 public reference comparisons."""
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from face_prepare import SECTIONS


def direct(reference, spatial, out):
    import scanpy as sc
    import tangram as tg
    import torch

    out.mkdir(exist_ok=False)
    torch.set_num_threads(1)
    ref = ad.read_h5ad(reference)
    st = ad.read_h5ad(spatial)
    sc.tl.rank_genes_groups(ref, groupby="general_annotation", use_raw=False)
    panel = pd.DataFrame(ref.uns["rank_genes_groups"]["names"]).iloc[:100]
    markers = list(np.unique(panel.melt().value.values))
    tg.pp_adatas(ref, st, genes=markers)
    result = tg.map_cells_to_space(ref, st, mode="clusters", cluster_label="general_annotation", device="cpu",
                                   density_prior="rna_count_based", lambda_d=1, learning_rate=.1,
                                   num_epochs=500, random_state=42, scale=True, verbose=False)
    tg.project_cell_annotations(result, st, annotation="general_annotation")
    result.write_h5ad(out/"mapping.h5ad")
    st.obsm["tangram_ct_pred"].to_csv(out/"cell-type-scores.tsv", sep="\t", index_label="spot_id")
    with (out/"training-genes.json").open("x") as f:
        json.dump(list(ref.uns["training_genes"]), f)


def compare(section, original, packaged, receipt):
    spec = SECTIONS[section]
    def scores(folder):
        return pd.read_csv(folder/"cell-type-scores.tsv", sep="\t", index_col=0)
    a,b=scores(original),scores(packaged)
    if a.shape != (spec.spots, spec.categories) or not a.index.equals(b.index) or not a.columns.equals(b.columns):
        raise ValueError("Incomplete or differently ordered spatial scores")
    left=ad.read_h5ad(original/"mapping.h5ad")
    right=ad.read_h5ad(packaged/"mapping.h5ad")
    if left.shape != (spec.categories, spec.spots) or not left.obs_names.equals(right.obs_names) or not left.var_names.equals(right.var_names):
        raise ValueError("Source and spatial mapping axes differ")
    score_diff = np.abs(a.to_numpy()-b.to_numpy())
    map_diff = np.abs(left.X-right.X)
    if not np.isfinite(score_diff).all() or not np.isfinite(map_diff).all():
        raise ValueError("Unassessable nonfinite mapping or scores")
    markers = json.loads((original/"training-genes.json").read_bytes())
    direct_training = left.uns["train_genes_df"]
    wrapped_training = right.uns["train_genes_df"]
    if set(markers) != set(direct_training.index) or not direct_training.index.equals(wrapped_training.index):
        raise ValueError("Original and packaged training-gene identities differ")
    if not direct_training.columns.equals(wrapped_training.columns):
        raise ValueError("Original and packaged training metrics differ")
    gene_diff = np.abs(direct_training.to_numpy() - wrapped_training.to_numpy())
    if not np.isfinite(gene_diff).all():
        raise ValueError("Nonfinite training diagnostics")
    record=dict(paper="P094", section=section, reference_sample=spec.sample, reference_cells=spec.cells,
                reference_annotation="general_annotation", reference_categories=spec.categories, spots=spec.spots,
                epochs=500, device="cpu", seed=42, selected_ranked_markers_per_type=100,
                shared_training_genes=len(markers), training_diagnostic_values=int(gene_diff.size),
                max_training_diagnostic_abs=float(gene_diff.max()),
                published_training_genes=spec.published_genes, source_and_packaged_weight_values=int(map_diff.size),
                max_source_packaged_mapping_abs=float(map_diff.max()), source_and_packaged_score_values=int(score_diff.size),
                max_source_packaged_score_abs=float(score_diff.max()),
                matching_dominant_score_labels=int((a.idxmax(axis=1)==b.idxmax(axis=1)).sum()),
                numerical_comparison_passed=bool(max(map_diff.max(), score_diff.max(), gene_diff.max()) <= 1e-6),
                historical_qualification="Alternate public reference. The original cleaned labels, section-specific reference object and full published numeric scores are unavailable in the public atlas objects.")
    with receipt.open("x") as f:
        json.dump(record,f,indent=2);f.write("\n")
    if not record["numerical_comparison_passed"]:
        raise ValueError("Original and packaged comparison exceeded 1e-6; retain the discrepancy")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="operation", required=True)
    run=sub.add_parser("direct")
    for name in ("reference","spatial","out"): run.add_argument(name,type=Path)
    audit=sub.add_parser("compare")
    audit.add_argument("section", choices=SECTIONS)
    for name in ("original", "packaged", "receipt"):
        audit.add_argument(name, type=Path)
    args=p.parse_args()
    if args.operation=="direct": direct(args.reference,args.spatial,args.out)
    else: compare(args.section, args.original, args.packaged, args.receipt)
