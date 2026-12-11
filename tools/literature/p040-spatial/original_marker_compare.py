"""Compare P040 marker outputs against independent base-R and original mclust results."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path


def table(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def index(rows, keys):
    result = {tuple(row[k] for k in keys): row for row in rows}
    if len(rows) != len(result):
        raise ValueError(f"Duplicate keys among {keys}")
    return result


def finite_match(actual, expected, maxima, field, abs_tol=1e-12, rel_tol=1e-12):
    if actual == "NA" or expected == "NA":
        if actual != expected:
            raise ValueError(f"{field} has different missing-value status")
        return
    x, y = float(actual), float(expected)
    if x == y:
        return
    if not math.isfinite(x) or not math.isfinite(y) or not math.isclose(x, y, rel_tol=rel_tol, abs_tol=abs_tol):
        raise ValueError(f"{field} failed comparison: {actual} vs {expected}")
    maxima[field] = max(maxima.get(field, 0.0), abs(x - y))


def compare(means, fits, ref, fault):
    mean_rows = index(table(means / "marker-means.tsv"), ("marker", "celltype_level2"))
    expected_means = index(table(ref / "group-means.tsv"), ("marker", "celltype_level2"))
    if mean_rows.keys() != expected_means.keys():
        raise ValueError("Different marker or cell-type groups")
    counts = {}
    mean_diff = {"mean_exprs": 0.0}
    for (marker, group), row in mean_rows.items():
        expected = expected_means[marker, group]
        count = int(row["ncells"])
        if count != int(expected["ncells"]) or counts.setdefault(group, count) != count:
            raise ValueError(f"Different counts for {marker}, {group}")
        finite_match(row["mean_exprs"], expected["mean_exprs"], mean_diff, "mean_exprs")
    ref_fits = index(table(ref / "marker-snr.tsv"), ("marker",))
    computed_fits = index(table(fits / "marker-snr.tsv"), ("marker",))
    if computed_fits.keys() != ref_fits.keys():
        raise ValueError("Different marker sets in fitted models")
    classes = ("class1_n", "class2_n")
    estimates = ("bic", "log_likelihood", "class1_mean", "class2_mean", "signal", "noise", "snr")
    deltas = dict.fromkeys(estimates, 0.0)
    model_counts = Counter()
    failed = []
    diagnostics = []
    for (marker,), row in computed_fits.items():
        r = ref_fits[marker,]
        if row["diagnostic"]:
            diagnostics.append({"marker": marker, "message": row["diagnostic"]})
        if r["model"] == "NA":
            if row["status"] != "failed":
                raise ValueError(f"{marker}: expected a failed original fit")
            failed.append(marker)
            continue
        if row["status"] != "completed" or any(row[f] != r[f] for f in ("model", "components", *classes)):
            raise ValueError(f"{marker}: model, component or classification difference")
        if sum(int(row[c]) for c in classes) != int(row["cells"]):
            raise ValueError(f"{marker}: incomplete classification")
        for field in estimates:
            finite_match(row[field], r[field], deltas, field)
        model_counts[row["model"]] += 1
    cases = table(fault / "cases.tsv")
    expected_codes = {"partial": 2, "no-types": 2, "no-file": 3, "no-package": 3, "existing-output": 2}
    if {r["case"]: int(r["exit_code"]) for r in cases} != expected_codes:
        raise ValueError("One or more warning/skip/failure checks did not run as expected")
    bad_rows = table(fault / "partial" / "marker-snr.tsv")
    if [r["status"] for r in bad_rows] != ["completed", "failed", "failed"]:
        raise ValueError("Did not retain the usable marker beside the failed controls")
    inspected = (means / "marker-means.tsv", ref / "group-means.tsv", fits / "marker-snr.tsv",
                 ref / "marker-snr.tsv", fault / "cases.tsv")
    return {
        "status": "PASS", "comparison_tolerances": {"absolute": 1e-12, "relative": 1e-12},
        "group_means": {"runtime": table(means / "runtime.tsv")[0], "celltype_groups": len(counts),
                        "type_markers": len({marker for marker, _ in mean_rows}), "compared": len(mean_rows),
                        "grouped_cells": sum(counts.values()), "independent_count_mismatches": 0,
                        "maximum_absolute_difference": mean_diff["mean_exprs"],
                        "reference": "Independent base-R mean for each deposited marker and cell group"},
        "marker_snr": {"runtime": table(fits / "runtime.tsv")[0], "compared": len(computed_fits),
                       "seed": 220224, "selected_variance_models": dict(model_counts),
                       "failed_markers": failed, "diagnostics": diagnostics,
                       "fitted_model_and_class_size_mismatches": 0, "maximum_absolute_differences": deltas,
                       "reference": "Author-style apply over sequential marker rows and direct attached Mclust(x,G=2), with empirical means of classified cells"},
        "behavior_checks": cases, "partial_fit_diagnostics": [{k: r[k] for k in ("marker", "status", "diagnostic")} for r in bad_rows],
        "compared_tsv_sha256": {str(p.parent.name + "/" + p.name): digest(p) for p in inspected}
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for label in ("means", "fits", "reference", "fault"):
        parser.add_argument(label, type=Path)
    paths = parser.parse_args()
    print(json.dumps(compare(paths.means, paths.fits, paths.reference, paths.fault), indent=2, allow_nan=False))
