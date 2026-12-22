#!/usr/bin/env python3
"""Check three artMS profiles against separately produced R tables (Python 3.10+)."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

EXPECTED = {
    # prepared, processed, protein-runs, tests, missing side, exhausted AFT, finite tests
    "PH": (10508, 8, 5, 2, 1, 0, 1),
    "AB": (18700, 12, 6, 2, 0, 0, 2),
    "UPS": (100386, 84462, 12764, 2212, 5, 1, 2206),
}
TABLES = [
    ("source.tsv", "../msstats-input.tsv", (), "Intensity"),
    ("reference/results-mss-FeatureLevelData.txt", "processed-features.tsv",
     ("FEATURE", "RUN"), "INTENSITY ABUNDANCE newABUNDANCE predicted"),
    ("reference/results-mss-ProteinLevelData.txt", "protein-runs.tsv",
     ("Protein", "RUN"), "LogIntensities MissingPercentage"),
    ("reference/results.txt", "comparisons.tsv", ("Protein", "Label"),
     "log2FC SE Tvalue DF pvalue adj.pvalue MissingPercentage ImputationPercentage"),
    ("reference/results_ModelQC.txt", "model-qc.tsv", ("Protein", "RUN"),
     "ABUNDANCE MissingPercentage residuals fitted"),
    ("reference/results-mss-groupQuant.txt", "group-quantification.tsv", ("Protein",), "*"),
    ("reference/results-mss-sampleQuant.txt", "sample-quantification.tsv", ("Protein",), "*"),
    ("reference/results_experimentPower.txt", "experiment-power.tsv", (), "*"),
    ("reference/results_sampleSize.txt", "sample-size.tsv", (), "*"),
]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    h = hashlib.sha256()
    with file.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def table(file, keys):
    data = {}
    with file.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames
        require(header and len(header) == len(set(header)), f"{file} missing or duplicate header")
        for index, row in enumerate(reader, 1):
            key = tuple(row[k] for k in keys) if keys else index
            require(key not in data and None not in row and None not in row.values(),
                    f"{file} duplicate or malformed row {key}")
            data[key] = row
    require(data, f"{file} is empty")
    return header, data


def compare(source, native, keys, numeric):
    names, original = table(source, keys)
    columns, actual = table(native, keys)
    extra = ["ci95_lower", "ci95_upper"] if native.name == "comparisons.tsv" else []
    require(names + extra == columns, f"{native} columns differ from R")
    require(original.keys() == actual.keys(), f"{native} missing or extra identities")
    numbers = set(names) - set(keys) if numeric == "*" else set(numeric.split())
    errors = {}
    for key, row in original.items():
        for name, text in row.items():
            value = actual[key][name]
            if text == value:
                continue
            where = f"{native.name} {key} {name} expected {text}, got {value}"
            require(name in numbers and text not in ("NA", "NaN", "Inf", "-Inf"), where)
            x, y = float(text), float(value)
            error = abs(x-y)
            limit = 0 if name in ("Intensity", "INTENSITY", "DF", "numSample") else 1e-9
            if name == "Tvalue":
                limit = max(limit, 1e-10 * abs(x))
            require(math.isfinite(x) and math.isfinite(y) and error <= limit, where)
            errors[name] = max(errors.get(name, 0), error)
    return dict(rows=len(actual), fields=len(names), max_abs=errors, reference_sha256=digest(source))


def check(data, dest, profile):
    results = dest / "results"
    counts = EXPECTED[profile]
    outputs = [results / name for _, name, _, _ in TABLES]
    outputs.extend([results / "summaries.tsv", results / "finite-tests.tsv", dest / "WARNINGS.md"])
    for item in outputs:
        require(item.is_file(), f"Successful Java run omitted {item}")
    sizes = [*counts[:4], counts[2], counts[3], counts[3], 228, 171]
    tables = {}
    for (ref, filename, keys, numeric), size in zip(TABLES, sizes, strict=True):
        stats = compare(data / ref, results / filename, keys, numeric)
        require(stats["rows"] == size, f"{filename} expected {size} rows")
        tables[Path(filename).name] = stats
    _, fits = table(results / "summaries.tsv", ("Protein",))
    _, tests = table(results / "comparisons.tsv", ("Protein",))
    _, finite = table(results / "finite-tests.tsv", ("Protein",))
    exhausted = {k for k, r in fits.items() if r["status"] == "AFT_ITERATION_LIMIT"}
    require(exhausted == ({("P02753upsedyp|RET4_HUMAN_upsedyp",)} if profile == "UPS" else set()),
            "Incorrect iteration-limit classification")
    missing = {k for k, r in tests.items() if r["issue"] == "oneConditionMissing"}
    require((len(missing), len(exhausted), len(finite)) == counts[4:], "Wrong exclusion counts")
    require({k: r for k, r in tests.items() if k not in missing | exhausted} == finite,
            "Convergence or missing-side exclusion failed")
    warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
    require("Reference design" in warnings and (not exhausted or "AFT_ITERATION_LIMIT" in warnings)
            and (not missing or "oneConditionMissing" in warnings), "Missing required warning")
    imputed = sum(int(row["imputed"]) for row in fits.values())
    require(imputed == (7996 if profile == "UPS" else 0), "Incorrect imputation count")
    omitted = {k for k, r in fits.items() if r["status"] == "NO_USABLE_ABUNDANCE"}
    require(omitted == ({("Q8IU81",)} if profile == "AB" else set())
            and all(fits[k]["runs"] == "0" for k in omitted), "Wrong protein omission")
    require(set(tests) == set(fits) - omitted and all(fits[k]["status"] in ("OK", "AFT_ITERATION_LIMIT")
                                                     for k in tests), "Wrong protein fit status")
    return dict(tables=tables, missing_side=len(missing), aft_limit=len(exhausted), finite=len(finite),
                imputed_cells=imputed,
                inputs={k: digest(data / k) for k in ("keys.tsv", "evidence.tsv", "contrast.tsv")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("data", "out", "jar"):
        parser.add_argument("--"+option, required=True, type=Path)
    args = parser.parse_args()
    if not args.jar.is_file():
        raise FileNotFoundError(args.jar)
    args.out.mkdir(parents=True)
    summary = {}
    for profile in EXPECTED:
        data = args.data / profile
        dest = args.out / profile
        run = subprocess.run([args.java, "-Xmx2g", "-jar", args.jar, "artms", "quantify-native",
                              "--keys", data/"keys.tsv", "--contrasts", data/"contrast.tsv",
                              "--evidence", data/"evidence.tsv", "--out", dest, "--modification",
                              "PH" if profile == "PH" else "AB", "--no-config", "--no-log"])
        if run.returncode:
            return run.returncode
        summary[profile] = check(data, dest, profile)
        print(profile, summary[profile]["finite"], "finite converged comparisons")
    (args.out / "checks.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except FileNotFoundError as exc:
        print("SKIP3. Restore Java, the JAR and reference files before rerunning.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, csv.Error) as exc:
        print("FAIL2. Inspect the inputs, R reference and new output directory.", exc, file=sys.stderr)
        sys.exit(2)
