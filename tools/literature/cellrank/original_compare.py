"""Compare a project result to original_direct.py reference files."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.io import mmread


def compare(reference, result, scores_only=False):
    with np.load(reference / "axes.npz") as axes, (result / "cells.tsv").open(encoding="utf8", newline="") as f:
        cells = list(csv.DictReader(f, delimiter="\t"))
        assert [r["cell_id"] for r in cells] == list(axes["cells"])
        num_cells = len(axes["cells"])
        gene_ids = list(axes["genes"])
    report = {"cells": num_cells, "genes": len(gene_ids), "cell_order_matches": True}
    if (reference / "cytotrace.npz").is_file():
        with (result / "genes.tsv").open(encoding="utf8", newline="") as stream:
            genes = list(csv.DictReader(stream, delimiter="\t"))
        assert [r["gene_id"] for r in genes] == gene_ids
        with np.load(reference / "cytotrace.npz") as arr:
            assert np.array_equal(arr["counts"], [int(r["ct_num_exp_genes"]) for r in cells])
            assert np.array_equal(arr["selected"], [r["ct_correlates"] == "true" for r in genes])
            report["genes_selected"] = int(arr["selected"].sum())
            for col, key, rows in [("ct_score", "score", cells), ("ct_pseudotime", "pseudotime", cells),
                                    ("ct_gene_corr", "corr", genes)]:
                observed = np.array([np.nan if r[col] == "NA" else float(r[col]) for r in rows])
                assert np.array_equal(np.isnan(observed), np.isnan(arr[key]))
                report["max_abs_" + key] = float(np.nanmax(np.abs(observed - arr[key])))
            report["undefined_gene_correlations"] = int(np.isnan(arr["corr"]).sum())
    if not scores_only and (reference / "transition.npz").is_file():
        direct = sparse.load_npz(reference / "transition.npz")
        observed = mmread(result / "transition.mtx").tocsr()
        assert direct.shape == observed.shape == (num_cells, num_cells)
        difference = direct - observed
        report.update(transition_nnz=observed.nnz, direct_nnz=direct.nnz,
                      rows_checked=num_cells, differing_probabilities=difference.nnz,
                      max_abs_transition=float(np.max(np.abs(difference.data), initial=0)),
                      sparse_support_changes=(direct.astype(bool) != observed.astype(bool)).nnz,
                      max_row_sum_error=float(np.max(np.abs(np.asarray(observed.sum(axis=1)) - 1))))
        assert np.isfinite(observed.data).all() and np.all(observed.data >= 0)
        assert report["max_row_sum_error"] < 1.1e-7
    return report


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
