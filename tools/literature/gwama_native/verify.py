#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged gwama-native command with the archived GWAMA 2.2.2 marker probe.

Requires Python 3.11+ and Java. All reference inputs are synthetic. No GWAMA
installation is required. The CLI tables in the archive were rounded and used
lambda 1 even in the two explicit-lambda cases. Use the original marker values.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess


ROOT = Path(__file__).resolve().parents[3]
REFERENCE = ROOT / "src/test/resources/org/jlinalg/omics/gwama/ORIGINAL-MATH-REFERENCE.json.gz"
REFERENCE_SHA = "09db113e27ff865f0a214404e6289e1157e1e52401fcd8d457db88218f6023ad"
SOURCE_SHA = "f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a"
FIELDS = {
    "studies": "studies", "beta": "beta", "se": "standardError",
    "lower95_beta": "lower95Beta", "upper95_beta": "upper95Beta",
    "z": "z", "p": "pValue", "neg_log10_p": "negativeLog10P",
    "q": "q", "q_p": "qPValue", "i2": "iSquared",
    "or": "oddsRatio", "or_se": "oddsRatioStandardError",
    "lower95_or": "lower95OddsRatio", "upper95_or": "upper95OddsRatio",
}


def check(ok, context):
    if not ok:
        raise ValueError(context)


def reference_cases():
    raw = REFERENCE.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == REFERENCE_SHA, "Restore the pinned GWAMA reference")
    ref = json.loads(gzip.decompress(raw))
    check(ref["source_archive"]["sha256"] == SOURCE_SHA and not ref["original_source_patched"]
          and not ref["java_used_to_generate_references"], "Unexpected reference provenance")
    cases = ref["cases"]
    check(len(cases) == len({c["case"] for c in cases}) == 10, "Incomplete GWAMA reference")
    return cases


def run(java, jar, out, name, scale, model, correction, rows):
    folder = out / name
    folder.mkdir()
    with (folder / "input.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        fields = ("or", "lower95") if scale == "or" else ("beta", "se")
        writer.writerow(("trait", "marker", "cohort", "ea", "nea", *fields))
        writer.writerows(rows)
    command = [java, f"-Djava.io.tmpdir={folder}", "-jar", str(jar), "gwama-native",
               "--input", "input.tsv", "--scale", scale, "--model", model,
               "--output-lambda", str(correction), "--out", "fit"]
    with (folder / "command.log").open("wb") as log:
        code = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=180).returncode
    check(code == 0, f"{name} exited {code}. Inspect {folder / 'command.log'}")
    actual = {}
    with (folder / "fit/results.tsv").open(encoding="utf-8", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        header = table.fieldnames or []
        check(len(header) == len(set(header)) and
              set(FIELDS).union({"trait", "marker", "model", "ea", "nea", "tau2"}) <= set(header),
              f"{name} unexpected result columns")
        for record in table:
            check(None not in record and None not in record.values(), f"{name} malformed result row")
            key = record["trait"], record["marker"]
            check(key not in actual, f"{name} duplicate result {key}")
            check((record["model"], record["ea"], record["nea"]) == (model, "A", "G"),
                  f"{name} unexpected model or orientation at {key}")
            tau = float(record["tau2"])
            check(math.isfinite(tau) and tau >= 0 and (model == "random" or tau == 0),
                  f"{name} invalid variance at {key}")
            actual[key] = record
    return actual


def compare(field, expected, actual, label):
    """Match GwamaMathTest's tolerance, including exact zero and nonfinite policies."""
    if not math.isfinite(expected):
        ok = math.isnan(actual) if math.isnan(expected) else actual == expected
        check(ok, f"{label} {field} expected {expected}, got {actual}")
        return None
    if field == "p":
        tolerance = 0.0 if expected == 0 else 2e-12 * abs(expected) + 16 * math.ulp(0.0)
    else:
        tolerance = 2e-12 * max(1.0, abs(expected))
    error = abs(actual - expected)
    check(error <= tolerance, f"{label} {field} expected {expected}, got {actual}, tolerance {tolerance}")
    return error


def verify_case(java, jar, out, case, worst):
    name = case["case"]
    model = "random" if case["random_effect"] else "fixed"
    # For quantitative probe inputs the log-OR route preserves beta and SE
    # and makes the original probe's exponential transforms available too.
    scale = "or" if case["binary"] else "log-or"
    correction = case["explicit_output_lambda"]
    inputs = []
    expected = {}
    for variant in case["variants"]:
        key = ("T1", variant["id"])
        expected[key] = variant["original_marker_values"]
        for item in variant["inputs"]:
            inputs.append((*key, f"C{item['cohort']}", "A", "G", item["first"], item["second"]))
    check(len(inputs) == case["complete_input_rows"] and len(expected) == case["complete_variants"],
          f"{name} incomplete reference")
    actual = run(java, jar, out, name, scale, model, correction, inputs)
    check(actual.keys() == expected.keys(), f"{name} unexpected marker set")
    nonfinite = zero_p = 0
    for key, values in expected.items():
        for field, original in FIELDS.items():
            target = float(values[original])
            error = compare(field, target, float(actual[key][field]), f"{name}/{key[1]}")
            if error is None:
                nonfinite += 1
            else:
                worst[field] = max(worst[field], error)
            if field == "p" and target == 0:
                zero_p += 1
    return dict(case=name, scale=scale, model=model, output_lambda=correction,
                input_rows=len(inputs), fits=len(actual), values_compared=len(actual) * len(FIELDS),
                nonfinite=nonfinite, exact_zero_p=zero_p)


def analytical(java, jar, out):
    # After orientation the effects are 1/2 and 2, with weights 4 and 1.
    # Q = 9/5 and C = 8/5 give tau^2 = 1/2. Random weights are 4/3 and 2/3.
    key = ("T1", "swapped")
    inputs = [(*key, "C0", "A", "G", ".5", ".5"), (*key, "C1", "G", "A", "-2", "1")]
    rows = run(java, jar, out, "swap-check", "log-or", "random", 1, inputs)
    check(set(rows) == {key}, "Missing or unexpected markers in swap check")
    expected = dict(studies=2, beta=1, se=math.sqrt(0.5), q=1.8, i2=4 / 9, tau2=0.5)
    for field, value in expected.items():
        compare(field, value, float(rows[key][field]), "swapped alleles")
    return dict(case="swapped alleles", model="random", values_compared=len(expected), expected=expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    java = shutil.which(args.java)
    check(java is not None, "Supply the Java executable with --java")
    java = str(Path(java).resolve(strict=True))
    jar = args.jar.resolve(strict=True)
    out = args.out.resolve()
    reference = reference_cases()
    out.mkdir(parents=True, exist_ok=False)
    worst = dict.fromkeys(FIELDS, 0.0)
    cases = [verify_case(java, jar, out, c, worst) for c in reference]
    counts = {k: sum(c[k] for c in cases)
              for k in ("input_rows", "fits", "values_compared", "nonfinite", "exact_zero_p")}
    check(counts == dict(input_rows=16028, fits=2122, values_compared=31830, nonfinite=90, exact_zero_p=20),
          f"Incomplete comparison {counts}")
    report = dict(status="PASS", reference_sha256=REFERENCE_SHA, source_sha256=SOURCE_SHA,
                  case_count=len(cases), **counts, max_abs_error=worst, cases=cases,
                  analytical=analytical(java, jar, out), original_executed=False, study_reproduced=False)
    (out / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                         encoding="utf-8", newline="\n")
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
