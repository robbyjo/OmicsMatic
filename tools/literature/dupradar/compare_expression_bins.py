"""Compare every packaged expression-bin summary and gene membership with both original R releases."""
import argparse
import csv
import hashlib
import json
import math
from itertools import zip_longest
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(reference, actual):
    exact = {"ID", "input_row", "genes", "cumulative_dups", "cumulative_all"}
    rows = 0
    maximum = 0.0
    with reference.open(newline="") as first, actual.open(newline="") as second:
        expected = csv.DictReader(first, delimiter="\t")
        received = csv.DictReader(second, delimiter="\t")
        if expected.fieldnames != received.fieldnames:
            raise ValueError(f"{reference}: mismatched header")
        for rows, (a, b) in enumerate(zip_longest(expected, received), start=1):
            if a is None or b is None:
                raise ValueError(f"{reference}: row count mismatch at {rows}")
            for key in a:
                if key in exact or a[key] in ("NA", "NaN") or b[key] in ("NA", "NaN"):
                    equal = a[key] == b[key]
                else:
                    left, right = float(a[key]), float(b[key])
                    equal = math.isclose(left, right, rel_tol=1e-14, abs_tol=1e-14)
                    maximum = max(maximum, abs(left-right))
                if not equal:
                    raise ValueError(f"{reference.name} row {rows}, {key}: upstream {a[key]}, packaged {b[key]}")
    return {"rows": rows, "max_absolute_numeric_difference": maximum}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    parser.add_argument("jar", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--output-dir", type=Path, help="New directory for a repeat qualification of another JAR")
    args = parser.parse_args()
    outputs = args.output_dir or args.stage
    if args.output_dir:
        outputs.mkdir()
    result = []
    for arm, version in [("current", "1.44.0"), ("historical", "1.36.0")]:
        for sample in ("dm", "dm.bad"):
            reference = args.stage / arm / sample
            actual = outputs / f"package-{arm}-{sample}"
            subprocess.run([args.java, "-jar", args.jar, "dupradar", "expression-bins", "--rates",
                            reference / "rates.tsv", "--out", actual], check=True)
            counts = {}
            for name in ("bins.tsv", "members.tsv"):
                counts[name] = compare(reference / name, actual / name)
            with (actual / "bins.tsv").open(newline="") as handle:
                bins = list(csv.DictReader(handle, delimiter="\t"))
            with (reference / "rates.tsv").open(newline="") as handle:
                n = sum(1 for _ in csv.DictReader(handle, delimiter="\t"))
            assert n == 23228 and len(bins) == 20
            result.append({"dupRadar": version, "sample": sample, "genes": n,
                           "rates_sha256": sha(reference / "rates.tsv"), "comparisons": counts,
                           "empty_bins": sum(int(r["genes"]) == 0 for r in bins),
                           "zero_cumulative_denominators": sum(int(r["cumulative_all"]) == 0 for r in bins),
                           "at_50th_percentile": bins[9], "at_100th_percentile": bins[-1]})
    output = outputs / "comparison.json"
    with output.open("x", encoding="utf-8") as handle:
        json.dump({"status": "PASS", "jar_sha256": sha(args.jar), "cases": result,
                   "source": "Original dupRadar_examples data. ENCODE RNA-seq example matrices dm and dm.bad.",
                   "interpretation": "For each bound, rows with RPK equal to its upper cutoff are excluded. The cumulative fraction divides total duplicate reads by total reads below the cutoff."},
                  handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
