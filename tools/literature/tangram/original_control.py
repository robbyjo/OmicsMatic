"""Direct original Tangram control using its distributed mouse single-cell and spatial H5ADs."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import tangram as tg
import torch


def main(work):
    torch.set_num_threads(1)
    ref = sc.read_h5ad(work / "public/test_ad_sc.h5ad")
    sp = sc.read_h5ad(work / "public/test_ad_sp.h5ad")
    out = work / "original"
    out.mkdir(exist_ok=False)
    mapping = tg.map_cells_to_space(ref, sp, mode="clusters", cluster_label="subclass_label", device="cpu",
                                    density_prior="rna_count_based", lambda_d=1, num_epochs=500,
                                    random_state=42, scale=True, verbose=False)
    tg.project_cell_annotations(mapping, sp, annotation="subclass_label")
    ge = tg.project_genes(mapping, ref, cluster_label="subclass_label", scale=True)
    mapping.write_h5ad(out / "mapping.h5ad")
    sp.obsm["tangram_ct_pred"].to_csv(out / "cell-type-scores.tsv", sep="\t", index_label="spot_id")
    ge.write_h5ad(out / "gene-expression.h5ad")
    df = tg.compare_spatial_geneexp(ge, sp)
    score = float(df[df["is_training"]]["score"].mean())
    train = float(mapping.uns["training_history"]["main_loss"][-1])
    expected = np.float32(0.0023217443)
    value = mapping.X[0, 0]
    auc = float(tg.eval_metric(pd.read_csv(work / "public/test_df.csv", index_col=0))[0]["auc_score"])
    receipt = dict(reference_cells=ref.n_obs, spatial_spots=sp.n_obs, types=mapping.n_obs,
                   genes=ge.n_vars, mapping_top_left=float(value), original_expected_top_left=float(expected),
                   match_at_authors_three_decimal_tolerance=bool(round(value, 3)==round(expected, 3)),
                   mean_training_gene_spatial_cosine=score, final_training_cosine=train,
                   rounded_training_cosines_agree=round(score, 3)==round(train, 3),
                   released_metric_auc=auc, original_expected_auc=0.750597829464878)
    (out / "ORIGINAL.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    main(parser.parse_args().work)
