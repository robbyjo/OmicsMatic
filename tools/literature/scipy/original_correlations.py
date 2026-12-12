"""Run each control against the installed SciPy release. All inputs are synthetic."""
import argparse
import csv
import hashlib
import inspect
import json
import warnings
from pathlib import Path

import numpy as np
import scipy
from scipy import stats


def cases():
    ordinary_x = [4, 1, 8, 3, 7, 9, 2, 6, 5]
    ordinary_y = [8, 3, 9, 6, 4, 7, 5, 1, 2]
    ties_x = [1, 1, 1, 2, 3, 3, 6, 7, 8]
    ties_y = [3, 3, 4, 1, 4, 6, 6, 7, 1]
    inputs = {
        "ordinary": (ordinary_x, ordinary_y),
        "ties": (ties_x, ties_y),
        "constant": ([1] * 5, [1, 2, 4, 3, 5]),
        "near_constant": ([1e14 + i / 16 for i in range(8)], ordinary_y[:8]),
        "two_positive": ([0, 1], [7, 9]),
        "two_negative": ([0, 1], [9, 7]),
        "two_constant": ([1, 1], [9, 7]),
        "three_exact_positive": ([1, 2, 3], [4, 6, 8]),
        "three_exact_negative": ([1, 2, 3], [8, 6, 4]),
        "near_perfect": ([0, 1, 2, 3, 4, 5], [0, 1, 2, 3, 4, 5.0006]),
        "near_negative": ([0, 1, 2, 3, 4, 5], [0, -1, -2, -3, -4, -5.0006]),
        "huge_finite": ([1e250, -1e250, 2e250, 0, -2e250], [1, -2, 0, 4, 3]),
        "tiny_finite": ([1e-250, -1e-250, 2e-250, 0, -2e-250], [1, -2, 0, 4, 3]),
        "one": ([1], [2]),
        "zero": ([], []),
        "nan": ([3, 2, np.nan, 1, 5], [5, 3, 1, 4, 2]),
        "nan_both_sides": ([2, np.nan, 5, 4, 8, 6], [5, 3, 1, np.nan, 2, 6]),
        "two_with_nan": ([1, np.nan], [4, 2]),
        "nan_to_two": ([1, np.nan, 5], [4, 3, 2]),
        "nan_to_one": ([1, np.nan, 5], [4, 3, np.nan]),
        "nan_to_zero": ([1, np.nan, np.nan], [np.nan, 2, 5]),
        "nan_to_constant": ([2, np.nan, 2, 2], [3, 2, 4, 5]),
        "positive_inf": ([3, np.inf, 0, 2, 4], [3, 1, 4, 5, 2]),
        "negative_inf": ([3, -np.inf, 0, 2, 4], [3, 1, 4, 5, 2]),
        "inf": ([3, np.inf, 0, -np.inf, 4], [3, 1, 4, 5, 2]),
        "nan_and_inf": ([3, np.inf, 0, np.nan, 4], [3, 1, 4, 5, 2]),
        "inf_to_one": ([np.inf, -np.inf, 4, 5], [3, 1, np.nan, 2]),
    }
    return inputs


def safe(value):
    arr = np.asarray(value, dtype=float)
    if arr.ndim:
        return [safe(item) for item in arr]
    v = float(arr)
    if np.isnan(v):
        return "NaN"
    if np.isposinf(v):
        return "Infinity"
    if np.isneginf(v):
        return "-Infinity"
    return v


def call(function, args, kwargs):
    record = {}
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        try:
            result = function(*args, **kwargs)
            record["status"] = "returned"
            record["statistic"], record["pvalue"] = (safe(item) for item in result)
        except (TypeError, ValueError, FloatingPointError, IndexError) as error:
            record.update(status="exception", exception=type(error).__name__, message=str(error))
        record["warnings"] = [{"category": w.category.__name__, "message": str(w.message)} for w in seen]
    return record


def diagnostics():
    x = np.array([2., 7., 1., 4., 3.])
    y = np.array([6., 2., 7., 5., 3.])
    z = np.array([4., 2., 5., 3., 1.])
    matrix = np.column_stack((x, y, z))
    missing = matrix.copy()
    missing[1, 2] = np.nan
    masked = np.ma.array(x, mask=[False, True, False, False, False])
    calls = [
        ("column_variables", stats.spearmanr, (matrix,), {"axis": 0}),
        ("row_variables", stats.spearmanr, (matrix.T,), {"axis": 1}),
        ("flatten_two_arrays", stats.spearmanr, (matrix, np.flip(matrix, axis=1)), {"axis": None}),
        ("matrix_nan_propagate", stats.spearmanr, (missing,), {"nan_policy": "propagate"}),
        ("matrix_nan_omit", stats.spearmanr, (missing,), {"nan_policy": "omit"}),
        ("matrix_nan_raise", stats.spearmanr, (missing,), {"nan_policy": "raise"}),
        ("masked_array_pearson", stats.pearsonr, (masked, y), {}),
        ("masked_array_spearman", stats.spearmanr, (masked, y), {}),
        ("mstats_masked_spearman", stats.mstats.spearmanr, (masked, y), {}),
        ("physically_removed_spearman", stats.spearmanr, (x[~masked.mask], y[~masked.mask]), {}),
        ("pearson_less_keyword", stats.pearsonr, (x, y), {"alternative": "less"}),
    ]
    extra = {key: call(function, args, kwargs) for key, function, args, kwargs in calls}
    try:
        ci = stats.pearsonr(x, y).confidence_interval(.95)
        extra["pearson_result_ci"] = {"status":"returned","confidence_level":.95,"low":safe(ci.low),"high":safe(ci.high)}
    except AttributeError as error:
        extra["pearson_result_ci"] = {"status":"exception","exception":"AttributeError","message":str(error)}
    return extra


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    results = []
    for name, (x, y) in cases().items():
        path = args.out / (name + ".tsv")
        with path.open("w", newline="") as stream:
            w = csv.writer(stream, delimiter="\t", lineterminator="\n")
            w.writerow(["sample", "X", "Y"])
            w.writerows((f"s{i+1}", safe(a), safe(b)) for i, (a, b) in enumerate(zip(x, y)))
        for method, function in [("pearson", stats.pearsonr), ("spearman", stats.spearmanr)]:
            alternative_supported = "alternative" in inspect.signature(function).parameters
            alternatives = ["two-sided", "less", "greater"] if alternative_supported and name in {
                "ordinary", "ties", "two_negative", "near_perfect", "three_exact_negative"
            } else ["two-sided"]
            policies = ["propagate", "omit", "raise"] if method == "spearman" and any(
                word in name for word in ["nan", "inf"]
            ) else ["propagate"]
            for policy in policies:
                for alt in alternatives:
                    opts = {"alternative": alt} if alternative_supported else {}
                    if method == "spearman":
                        opts["nan_policy"] = policy
                    a, b = np.array(x, dtype=float), np.array(y, dtype=float)
                    result = call(function, (a, b), opts)
                    count = len(x)
                    with np.errstate(invalid="ignore", over="ignore"):
                        missing_branch = np.isnan(np.sum(np.column_stack((a, b))))
                    if method == "spearman" and policy == "omit" and missing_branch:
                        count = int(np.sum(np.isfinite(a) & np.isfinite(b)))
                    result.update(case=name, method=method, alternative=alt, nan_policy=policy, n=count)
                    results.append(result)
    record = {"scipy":scipy.__version__, "numpy":np.__version__,
              "source_script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "pairs":results, "diagnostics":diagnostics()}
    (args.out / "results.json").write_text(json.dumps(record, allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main()
