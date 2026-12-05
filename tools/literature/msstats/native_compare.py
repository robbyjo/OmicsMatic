"""Reproduce the native MSstats fixed-effects comparison against the original 4.8.7 spike-in tables."""
import argparse
import csv
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess

DATA = Path(__file__).resolve().parents[3] / "docs/literature/msstats"
PINS = {
    "FIXED-CONTROLS.tsv": "0302d7c20b5d62d79fb46b39598d766afa22131991c10950bbed18aaeef17fbf",
    "SPIKEIN-RUNS.tsv": "440981aca395cd38d52372d39f4a086a11c2ed7347a8d3cff1f43cd4cbb00e51",
    "SPIKEIN-CONTRASTS.tsv": "60715cba31cc4677f245add76154e6587a4493585f7ae3ab67a84eb8de51c706",
}
LIMITS = {
    "log2FC": 1e-12, "SE": 1e-12, "Tvalue": 2e-11, "DF": 0.0,
    "pvalue": 2e-15, "adj.pvalue": 1e-14,
    "MissingPercentage": 1e-15, "ImputationPercentage": 1e-15,
    "ci95_lower": 2e-12, "ci95_upper": 2e-12,
}
COLUMNS = ["Protein", "Label", "log2FC", "SE", "Tvalue", "DF", "pvalue", "adj.pvalue",
           "issue", "MissingPercentage", "ImputationPercentage", "ci95_lower", "ci95_upper"]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Invalid table header in {path}")
        return reader.fieldnames, list(reader)


def write(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as dst:
        table = csv.DictWriter(dst, columns, delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def keyed(rows):
    result = {(r["Protein"], r["Label"]): r for r in rows}
    if len(result) != len(rows):
        raise ValueError("Duplicate protein and contrast label")
    return result


def compare(mode, expected, observed):
    left, right = keyed(expected), keyed(observed)
    if left.keys() != right.keys() or len(left) != 90:
        raise ValueError(f"{mode}: source and native protein/contrast keys differ")
    errors = dict.fromkeys(LIMITS, 0.0)
    signs = coverage = corrected = 0
    for key, original in left.items():
        actual = right[key]
        if actual["issue"] != original["issue"]:
            raise ValueError(f"{mode} {key}: source issue {original['issue']}, native {actual['issue']}")
        for field, limit in LIMITS.items():
            a, b = float(original[field]), float(actual[field])
            error = abs(a - b)
            if not (math.isfinite(a) and math.isfinite(b) and error <= limit):
                raise ValueError(f"{mode} {key} {field}: original {a}, native {b}, tolerance {limit}")
            if field in ("pvalue", "adj.pvalue") and a < 1e-10:
                # Source computes a two-sided P value using a subtraction from one.
                ulps = 2 if field == "pvalue" else 12
                if not 0 < b <= 1 or error > ulps * math.ulp(1.0):
                    raise ValueError(f"{mode} {key}: low-tail {field} differs ({a}, {b})")
            errors[field] = max(errors[field], error)
        truth = float(original["expected_log2FC"])
        signs += float(actual["log2FC"]) * truth > 0
        coverage += float(actual["ci95_lower"]) <= truth <= float(actual["ci95_upper"])
        corrected += (float(original["adj.pvalue"]) < .05) == (float(actual["adj.pvalue"]) < .05)
    if signs != 90 or corrected != 90 or coverage != {"none": 25, "equalizeMedians": 30}[mode]:
        raise ValueError(f"{mode}: concentration direction, interval coverage or adjusted decision differs")
    return {"protein_contrast_keys": len(left), "exact_issue_labels": len(left),
            "max_absolute_difference": errors, "corrected_decisions_agree": corrected,
            "known_spike_direction_agreement": signs, "known_spike_within_technical_95pct_interval": coverage}


def execute(java, jar, dest, input_path, contrasts):
    args = [java, "-jar", str(jar.resolve()), "msstats", "compare-native", "--runs",
            str(input_path.resolve()), "--contrasts", str(contrasts.resolve()), "--out", str(dest.resolve())]
    process = subprocess.run(args, capture_output=True, text=True, check=False, timeout=300)
    if process.returncode:
        raise RuntimeError(f"{dest.name}: exit {process.returncode}: {process.stderr}")
    header, rows = read(dest / "results/comparisons.tsv")
    if header != COLUMNS or not (dest / "manifest.yaml").is_file():
        raise ValueError("Incomplete native result or missing output columns")

    return rows, dest / "WARNINGS.md"


def verify_issues(java, jar, work, all_runs, cols, groups):
    selected = []
    for row in all_runs:
        if row["normalization"] != "none":
            continue
        protein, group = row["Protein"], row["GROUP"]
        if ((protein == "bovine" and group == "C2") or (protein == "chicken" and group != "C1")
                or (protein == "yeast" and group == "C1")):
            continue
        selected.append({k: row[k] for k in cols if k != "normalization"})
    runs = work / "withheld-runs.tsv"
    write(runs, [k for k in cols if k != "normalization"], selected)
    weights = {"C2_minus_C1": (-1,1,0,0,0,0), "C3_minus_C2": (0,-1,1,0,0,0),
               "C5_minus_C4": (0,0,0,-1,1,0), "mean_C2_C3_minus_C1": (-1,.5,.5,0,0,0)}
    contrasts = work / "withheld-contrasts.tsv"
    write(contrasts, ["Label", *groups],
          [dict(Label=name, **dict(zip(groups, values))) for name, values in weights.items()])
    observed, warnings = execute(java, jar, work / "withheld", runs, contrasts)
    _, expected = read(DATA / "FIXED-CONTROLS.tsv")
    left, right = keyed(expected), keyed(observed)
    if left.keys() != right.keys() or len(left) != 24:
        raise ValueError("Withheld-group protein/contrast mismatch")
    counts = {}
    for key, original in left.items():
        actual = right[key]
        issue = original["issue"]
        counts[issue] = counts.get(issue, 0) + 1
        if issue != actual["issue"]:
            raise ValueError(f"{key}: expected issue {issue}, obtained {actual['issue']}")
        for field in original.keys() - {"Protein", "Label", "issue"}:
            a, b = original[field], actual[field]
            if a in {"NA", "NaN", "Inf", "-Inf"}:
                if a != b:
                    raise ValueError(f"{key} {field}: expected {a}, obtained {b}")
            elif not math.isclose(float(a), float(b), abs_tol=LIMITS[field], rel_tol=0):
                raise ValueError(f"{key} {field}: expected {a}, obtained {b}")
    if counts != {"oneConditionMissing": 7, "completeMissing": 2, "NA": 15}:
        raise ValueError(f"Original issue count changed: {counts}")
    if not warnings.is_file() or "oneConditionMissing" not in warnings.read_text(encoding="utf8"):
        raise ValueError("Missing actionable notice for source infinite effects")
    return {"control": "Withhold three protein/group subsets from the original technical run summaries",
            "rows": len(left), "issue_counts": counts, "weighted_contrast": "mean_C2_C3_minus_C1",
            "signed_infinities_missing_values_and_adjustments_verified": True}


def verify(jar, package_hash, java, work, out):
    if sha(jar) != package_hash or any(sha(DATA / n) != pin for n, pin in PINS.items()):
        raise ValueError("Restore the pinned JAR and original MSstats comparison tables")
    if out.exists() or work.exists():
        raise FileExistsError("Choose new work and output paths")
    work.mkdir(parents=True)
    groups = [f"C{i}" for i in range(1, 7)]
    contrasts = work / "contrasts.tsv"
    write(contrasts, ["Label", *groups],
          [dict(Label=f"{b}-{a}", **{g: int(g == b) - int(g == a) for g in groups})
           for a, b in combinations(groups, 2)])
    cols, all_runs = read(DATA / "SPIKEIN-RUNS.tsv")
    _, expected = read(DATA / "SPIKEIN-CONTRASTS.tsv")
    result = {}
    for mode in ("none", "equalizeMedians"):
        processed = [{k: v for k, v in r.items() if k != "normalization"}
                     for r in all_runs if r["normalization"] == mode]
        if len(processed) != 107 or {r["SUBJECT"] for r in processed} != {"1"}:
            raise ValueError("Unexpected original single-subject spike-in design")
        input_path = work / (mode + "-runs.tsv")
        write(input_path, [c for c in cols if c != "normalization"], processed)
        rows, _ = execute(java, jar, work / mode, input_path, contrasts)
        result[mode] = compare(mode, [r for r in expected if r["normalization"] == mode], rows)
        result[mode]["observed_protein_run_rows"] = len(processed)
    issues = verify_issues(java, jar, work, all_runs, cols, groups)
    if sha(jar) != package_hash:
        raise ValueError("JAR changed during qualification")
    record = {"original_release": "MSstats 4.8.7", "jar_sha256": package_hash,
              "source_sha256": PINS, "comparison_tolerances": LIMITS, "modes": result, "missing_condition_controls": issues,
              "scope": "Technical dilution benchmark with one biological-replicate label. Comparison intervals are derived from the original SE and DF."}
    with out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--jar-sha256", required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    verify(options.jar, options.jar_sha256, options.java, options.work, options.out)
