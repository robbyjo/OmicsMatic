"""Compare ordered original SciPy pairs with packaged Java statistics without sorting or dropping results."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path


def opener(path):
    return gzip.open(path, "rt", encoding="utf8", newline="") if path.suffix == ".gz" else path.open(encoding="utf8", newline="")


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
        return h.hexdigest()


def compare(reference, observed, samples=None):
    expected_header = ["feature_a", "feature_b", "n", "statistic", "pvalue"]
    result = dict(compared_pairs=0, matching_undefined_statistics=0, matching_undefined_probabilities=0,
                  max_abs_statistic_difference=0.0, max_abs_probability_difference=0.0,
                  max_relative_probability_difference_above_1e_300=0.0, numerical_mismatches=0, examples=[])
    with opener(reference) as left, opener(observed) as right:
        orig, native = csv.reader(left, delimiter="\t"), csv.reader(right, delimiter="\t")
        original_header = next(orig)
        if next(native) != expected_header:
            raise ValueError("Unexpected packaged output header")
        if original_header == ["feature_a", "feature_b", "rho", "pvalue", "chromosome", "cluster"] and samples is not None:
            orig = ([row[0], row[1], str(samples), row[2], row[3]] for row in orig)
        elif original_header != expected_header:
            raise ValueError("Supply the documented original score columns and study sample count")
        for a, b in itertools.zip_longest(orig, native):
            if a is None or b is None or len(a) != 5 or len(b) != 5 or a[:3] != b[:3]:
                raise ValueError("Original and native pair labels, order or sample counts differ")
            result["compared_pairs"] += 1
            for i, name in [(3, "statistic"), (4, "probability")]:
                target, value = float(a[i]), float(b[i])
                if math.isnan(target) and math.isnan(value):
                    key = "matching_undefined_statistics" if i == 3 else "matching_undefined_probabilities"
                    result[key] += 1
                    continue
                error = abs(target-value)
                valid = math.isfinite(target) and math.isfinite(value)
                if valid:
                    key = "max_abs_" + name + "_difference"
                    result[key] = max(result[key], error)
                    if i == 3:
                        valid = error <= 2e-12
                    elif target >= 1e-300:
                        relative = error / target
                        key = "max_relative_probability_difference_above_1e_300"
                        result[key] = max(result[key], relative)
                        valid = relative <= 2e-8
                    else:
                        valid = error <= 1e-307
                if not valid:
                    result["numerical_mismatches"] += 1
                    if len(result["examples"]) < 10:
                        result["examples"].append(dict(pair=a[:2], column=name, original=a[i], native=b[i]))
    if result["compared_pairs"] == 0:
        raise ValueError("Empty comparison")
    result.update(status="PASS" if result["numerical_mismatches"] == 0 else "FAIL",
                  reference_sha256=digest(reference), native_sha256=digest(observed))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--observed", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--samples", type=int, help="Number of observations in a complete study matrix")
    args = parser.parse_args()
    report = compare(args.reference, args.observed, args.samples)
    with args.out.open("x", encoding="utf8") as dest:
        json.dump(report, dest, indent=2, allow_nan=False)
        dest.write("\n")
    print(json.dumps(report, allow_nan=False))
    raise SystemExit(0 if report["status"] == "PASS" else 1)
