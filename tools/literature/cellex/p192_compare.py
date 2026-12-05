"""Compare every CELLEX output cell with a source-direct P192 analysis, reporting only software agreement."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

KEYS = [f"{m}.{k}" for m in ("det", "ep", "ges", "nsi") for k in ("esw", "esw_null", "pvals", "esw_s")]
KEYS.extend(["esmu", "essd"])


def frame(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows)
        columns = header[1:]
        index, values = [], []
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"Ragged row in {path.name}")
            index.append(row[0])
            values.append([float("nan") if v in ("", "NA", "NaN", "nan") else float(v) for v in row[1:]])
    if header[0] != "gene_id" or len(set(index)) != len(index) or len(set(columns)) != len(columns):
        raise ValueError(f"Invalid result axes in {path.name}")
    return index, columns, np.array(values, dtype=float)


def compare(reference, candidate, rtol, atol):
    report = {}
    for key in KEYS:
        name = key + ".tsv.gz"
        expected_index, expected_columns, a = frame(reference / name)
        actual_index, actual_columns, b = frame(candidate / name)
        if (set(expected_index) != set(actual_index)) or (set(expected_columns) != set(actual_columns)):
            report[key] = {"identical_axis_membership": False, "reference_shape": list(a.shape),
                           "candidate_shape": list(b.shape)}
            continue
        same_order = expected_index == actual_index and expected_columns == actual_columns
        if not same_order:
            row_lookup = {g: i for i, g in enumerate(actual_index)}
            col_lookup = {c: j for j, c in enumerate(actual_columns)}
            b = b[np.ix_([row_lookup[g] for g in expected_index], [col_lookup[c] for c in expected_columns])]
        finite = np.isfinite(a) & np.isfinite(b)
        diff = np.abs(a[finite] - b[finite])
        matched_nonfinite = (np.isnan(a) & np.isnan(b)) | (np.isposinf(a) & np.isposinf(b)) | (np.isneginf(a) & np.isneginf(b))
        report[key] = {
            "identical_axis_membership": True, "identical_axis_order": same_order, "shape": list(a.shape),
            "cells": int(a.size), "matched_finite": int(finite.sum()), "matched_nonfinite": int(matched_nonfinite.sum()),
            "nonfinite_mask_or_sign_disagreements": int((~(finite | matched_nonfinite)).sum()),
            "exact_or_matched_nonfinite": int((a[finite] == b[finite]).sum() + matched_nonfinite.sum()),
            "outside_tolerance": int((~(np.isclose(b, a, rtol=rtol, atol=atol, equal_nan=True))).sum()),
            "finite_rmse": float(np.sqrt(np.mean(np.square(diff)))) if diff.size else None,
            "max_finite_absolute_difference": float(diff.max()) if diff.size else None,
        }
        if key in ("esmu", "essd"):
            correlations = []
            changed, maximum = 0, 0.0
            for col in range(a.shape[1]):
                keep = finite[:, col]
                if not keep.any():
                    continue
                ar = rankdata(a[keep, col])
                br = rankdata(b[keep, col])
                displacement = np.abs(ar - br)
                changed += int(np.count_nonzero(displacement))
                maximum = max(maximum, float(displacement.max()))
                if np.ptp(ar) > 0 and np.ptp(br) > 0:
                    correlations.append(float(np.corrcoef(ar, br)[0, 1]))
            report[key]["within_cell_type_gene_ranks"] = {
                "scope": "paired finite genes, average ranks for ties",
                "rank_disagreements": changed, "maximum_rank_displacement": maximum,
                "cell_types_with_defined_correlation": len(correlations),
                "lowest_spearman_correlation": min(correlations) if correlations else None,
            }
    return {"relative_tolerance": rtol, "absolute_tolerance": atol, "outputs": report}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("direct_directory", type=Path)
    p.add_argument("packaged_directory", type=Path)
    p.add_argument("summary", type=Path)
    p.add_argument("--rtol", type=float, default=5e-7)
    p.add_argument("--atol", type=float, default=1e-8)
    a = p.parse_args()
    a.summary.write_text(json.dumps(compare(a.direct_directory, a.packaged_directory, a.rtol, a.atol), indent=2) + "\n", encoding="utf-8")
