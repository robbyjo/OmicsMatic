# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare two independent reference runs against a packaged MSstats Java CLI."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

CASES = {"paired": (189, 36), "nested": (378, 36), "crossed": (378, 36),
         "standard": (107, 18), "blocked": (107, 18), "mouse": (37572, 3131)}
FIELDS = ("log2FC", "SE", "Tvalue", "DF", "pvalue", "adj.pvalue")
VARIANCES = ("SubjectVariance", "ConditionSubjectVariance", "ResidualVariance")
FRACTIONS = ("MissingPercentage", "ImputationPercentage")
# Independent REML optimizers have different convergence criteria.
TOLERANCE = {"DF": 0., "log2FC": 1e-5, "SE": 1e-5, "Tvalue": 5e-5,
             "pvalue": 1e-5, "adj.pvalue": 1e-5, **dict.fromkeys(FRACTIONS, 1e-12),
             **dict.fromkeys(VARIANCES, 5e-5)}


def digest(file):
    with file.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def read(path, *fields):
    with path.open(encoding="utf8", newline="") as stream:
        records = {}
        for item in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = tuple(item[k] for k in fields)
            if key in records or None in item or None in item.values():
                raise ValueError(f"Duplicate key or ragged row at {path}: {key}")
            records[key] = item
        return records


def compare(key, expected, actual, fields, maxima):
    for name in fields:
        a, b = expected[name], actual[name]
        if a in ("NA", "NaN") and b == "NA":
            continue
        if a in ("Inf", "-Inf") and a == b:
            continue
        x, y = float(a), float(b)
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f"{key} {name} special values differ: {a} vs {b}")
        delta = abs(x-y)
        if delta > TOLERANCE[name] * max(1.0, abs(x)):
            raise ValueError(f"{key} {name}: {a} vs {b}")
        maxima[name] = max(delta, maxima.get(name, 0.0))


def check(case, source, dest):
    keys = ("Protein", "Label")
    nruns, expected_n = CASES[case]
    runs = read(source / "runs.tsv", "Protein", "RUN")
    reference = read(source / "expected.tsv", *keys)
    result = read(dest / "results/comparisons.tsv", *keys)
    models = read(dest / "results/models.tsv", "Protein")
    if len(runs) != nruns or len(reference) != expected_n or reference.keys() != result.keys():
        raise ValueError(f"Unexpected run, protein or comparison set for {case}")
    if models.keys() != {(x[0],) for x in reference}:
        raise ValueError(f"Incomplete model table for {case}")
    original = read(source / "models.tsv", "Protein") if case != "mouse" else None
    if original and original.keys() != models.keys():
        raise ValueError("Reference model set differs")
    maxima, counts = {}, Counter()
    tested = selected = withheld = 0
    changed, improved = [], []
    warnings = Counter()
    default_hits = 0
    for key, ref in reference.items():
        row = result[key]
        model = models[key[:1]]
        status = model["Status"]
        target = original[key[:1]] if original else ref
        # An unidentifiable random effect produces a null fitted object in R.
        label = "none" if status == "unidentifiable" else model["Model"]
        if target["Model"] != label or ref["issue"] != row["issue"]:
            raise ValueError(f"Wrong model or issue at {case}, {key}")
        if original:
            fields = ("ResidualVariance",) if status == "aliasedComponents" else VARIANCES
            compare(key, target, model, fields, maxima)
            compare(key, ref, row, FRACTIONS, maxima)
        fields = FIELDS
        if status == "noTestDF" and model["Model"] == "subject":
            # The Java implementation withholds saturated mixed-fit diagnostics.
            if float(ref["DF"]) != 0 or any(row[k] != "NA" for k in ("log2FC", "SE", "Tvalue")):
                raise ValueError(f"Inconsistent saturated model at {key}")
            fields = ("DF", "pvalue", "adj.pvalue")
            withheld += 1
        if case == "mouse":
            if ref["Warnings"]:
                warnings[ref["Warnings"].strip()] += 1
            if ref["pvalue"] != "NA":
                # Preserve the default optimizer as a separate comparator.
                # Use a dense, independently optimized GLS fit for parity.
                q_default = float(ref["adj.pvalue"])
                q_native = float(row["adj.pvalue"])
                default_hits += int(q_default < .05)
                if (q_default < .05) != (q_native < .05):
                    changed.append(key[0])
                gain = float(ref["DefaultREML"]) - float(ref["GridREML"])
                if gain < -1e-5:
                    raise ValueError(f"Grid missed a better optimum at {key}")
                if gain > 1e-5:
                    improved.append(dict(
                        protein=key[0], status=status, criterion_decrease=gain,
                        default_variance_ratio=float(ref["DefaultRatio"]),
                        dense_variance_ratio=float(ref["GridRatio"]),
                        java_variance_ratio=float(model["SubjectVariance"]) / float(model["ResidualVariance"]),
                        default_effect=float(ref["log2FC"]), java_effect=float(row["log2FC"]),
                        default_se=float(ref["SE"]), java_se=float(row["SE"]),
                        default_q=q_default, dense_q=float(ref["GridQ"]), java_q=q_native))
                ref = {**ref, "log2FC": ref["GridFC"], "SE": ref["GridSE"], "Tvalue": ref["GridT"],
                       "pvalue": ref["GridP"], "adj.pvalue": ref["GridQ"]}
        compare(key, ref, row, fields, maxima)
        counts[ref["issue"]] += 1
        if ref["pvalue"] != "NA":
            tested += 1
            reject = float(ref["adj.pvalue"]) < .05
            if reject != (float(row["adj.pvalue"]) < .05):
                raise ValueError(f"Changed BH decision for {key}")
            selected += int(reject)
    report = dict(input_rows=len(runs), comparisons=len(result), finite_tests=tested,
                selected_at_005=selected, issues=dict(counts), withheld_diagnostics=withheld,
                model_counts=dict(Counter(m["Model"] for m in models.values())),
                model_status=dict(Counter(m["Status"] for m in models.values())),
                max_abs_difference=maxima)

    if case == "mouse":
        if (tested, withheld, counts["oneConditionMissing"]) != (1784, 171, 1165):
            raise ValueError("Unexpected test coverage on deposited paired sample summaries")
        report["default_lme4"] = dict(selected_at_005=default_hits, decisions_changed=sorted(changed),
                                     warning_rows=sum(warnings.values()), warnings=dict(warnings),
                                     criterion_improved=sorted(improved, key=lambda row: row["protein"]))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for arg in ("jar", "controls", "mouse", "out"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    report = {}
    for case in CASES:
        source = args.mouse if case == "mouse" else args.controls / case
        dest = args.out / case
        subprocess.run([args.java, "-jar", args.jar, "msstats", "compare-native",
                        "--runs", source / "runs.tsv", "--contrasts", source / "contrasts.tsv",
                        "--out", dest], check=True)
        report[case] = check(case, source, dest)
    output = args.out / "comparison.json"
    output.write_bytes((json.dumps(report, indent=2, allow_nan=False, sort_keys=True) + "\n").encode())
    print("Comparison SHA256", digest(output))


if __name__ == "__main__":
    main()
