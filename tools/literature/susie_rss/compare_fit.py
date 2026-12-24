# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the Java fit on the original R examples and compare every exported cell."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


CASES = ["chr8", "chr19", "reference", "coloc_D1", "coloc_D3", "coloc_D4",
         "signed", "weighted", "fixed", "null", "tie", "purity", "r045", "r045_weighted"]
HEADERS = {
    "pip": "variant_id pip posterior_mean",
    "effects": "effect V lbf",
    "posterior": "effect variant_id alpha mu mu2 lbf_variable",
    "elbo": "iteration elbo",
    "sets": "set effect coverage min_abs_corr mean_abs_corr median_abs_corr member_mass",
    "members": "set effect variant_id",
}
KEYS = {"variant_id", "effect", "iteration", "set"}
TOLERANCES = {"lbf_variable": 1e-6, "pip": 1e-8, "member_mass": 1e-8,
              "coverage": 1e-8, "min_abs_corr": 1e-12, "mean_abs_corr": 1e-12,
              "median_abs_corr": 1e-12}
DEFAULT = 1e-7


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path, columns=None):
    with path.open(encoding="utf8", newline="") as handle:
        data = csv.DictReader(handle, delimiter="\t")
        if columns is not None:
            check(data.fieldnames == columns, f"Unexpected columns in {path}")
        records = list(data)
    check(all(None not in r and None not in r.values() for r in records), f"Wrong row width in {path}")
    return records


def compare(case, source, dest):
    name = case["case"]
    n, k = int(case["variants"]), int(case["L"])
    expected = {"pip": n, "effects": k, "posterior": k * n,
                "elbo": int(case["niter"]), "sets": int(case["sets"])}
    maximum, absolute, counts, hashes = {}, {}, {}, {}
    for tab, fields in HEADERS.items():
        file = tab + ".tsv"
        ref = rows(source / file, fields.split())
        actual = rows(dest / file, fields.split())
        counts[tab] = len(actual)
        check(len(ref) == len(actual) == expected.get(tab, len(ref)), f"Row count for {name}/{tab}")
        hashes[file] = digest(dest / file)
        for i, (r, a) in enumerate(zip(ref, actual), 2):
            for field, value in r.items():
                where = f"{name}/{tab} row {i}, {field}"
                if field in KEYS:
                    check(a[field] == value, "Identifier or order mismatch at " + where)
                    continue
                left, right = float(value), float(a[field])
                check(math.isfinite(left) and math.isfinite(right), "Nonfinite value at " + where)
                error = abs(left - right)
                scaled = error / max(1.0, abs(left))
                check(scaled <= TOLERANCES.get(field, DEFAULT), f"Difference at {where}, R={left}, Java={right}")
                maximum[field] = max(scaled, maximum.get(field, 0.0))
                absolute[field] = max(error, absolute.get(field, 0.0))
    if name == "purity":
        sets = rows(dest / "sets.tsv")
        check(len(sets) == 1 and sets[0]["effect"] == "2", "Unexpected surviving purity effect")
        check(abs(float(sets[0]["coverage"]) - float(sets[0]["member_mass"])) > 1e-8,
              "Lost the distinction between reported coverage and retained member mass")
        check("member_mass" in (dest / "WARNINGS.md").read_text(encoding="utf8"), "Missing coverage warning")
    if name == "weighted":
        check("zero prior" in (dest / "WARNINGS.md").read_text(encoding="utf8"), "Missing prior warning")
    return dict(case=name, source=case["source"], counts=counts, maximum_scaled_error=maximum,
                maximum_absolute_error=absolute, java_sha256=hashes,
                reference_sha256={p.name: digest(p) for p in sorted(source.glob("*.tsv"))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for k in ["jar", "reference", "out"]:
        parser.add_argument("--" + k, type=Path, required=True)
    args = parser.parse_args()
    runtime = (args.reference / "runtime.txt").read_text(encoding="utf8").splitlines()
    check(runtime[1:] == ["susieR=0.14.2", "coloc=5.2.3", "estimate_residual_variance=FALSE",
                           "estimate_prior_method=optim", "n_purity=Inf"], "Unexpected reference runtime")
    cases = rows(args.reference / "cases.tsv")
    check([c["case"] for c in cases] == CASES, "Unexpected reference case roster")
    args.out.mkdir(parents=True, exist_ok=False)
    reports = []
    for case in cases:
        name = case["case"]
        source, dest = args.reference / name, args.out / name
        check(case["converged"] == "TRUE", "Unconverged reference fit for " + name)
        check(case["estimate_prior_variance"] in ("TRUE", "FALSE"), "Invalid prior mode")
        mode = "optim" if case["estimate_prior_variance"] == "TRUE" else "fixed"
        cmd = [args.java, "-Xmx2g", "-jar", str(args.jar), "susie-tools", "rss-fit",
               "--variants", str(source / "variants.tsv"), "--ld", str(source / "ld.tsv"),
               "--sample-size", case["n"], "--effects", case["L"], "--estimate-prior", mode,
               "--prior-variance", case["scaled_prior_variance"], "--tol", case["tol"],
               "--max-iterations", case["max_iter"], "--coverage", case["coverage"],
               "--min-abs-corr", case["min_abs_corr"], "--out", str(dest)]
        subprocess.run(cmd, check=True)
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf8"))
        check(status["exit_code"] == 0 and status["status"] in ("completed", "completed-with-warnings"),
              "Incomplete Java run for " + name)
        reports.append(compare(case, source, dest))
    totals = {key: sum(r["counts"][key] for r in reports) for key in HEADERS}
    worst = {key: max(r["maximum_scaled_error"].get(key, 0) for r in reports)
             for key in sorted(set().union(*(r["maximum_scaled_error"] for r in reports)))}
    report = dict(runtime=runtime, reference_cases_sha256=digest(args.reference / "cases.tsv"),
                  default_tolerance=DEFAULT, tolerances=TOLERANCES,
                  scale="max(1, abs(reference))", totals=totals, maximum_scaled_error=worst, cases=reports)
    (args.out / "comparison.json").write_bytes((json.dumps(report, indent=2) + "\n").encode())
    print(json.dumps(dict(totals=totals, maximum_scaled_error=worst)))


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as error:
        print(f"SKIP3. {error}. Restore Java and the complete R reference directory.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        print(f"FAIL2. {error}. Check the inputs and JAR and retry in a new directory.", file=sys.stderr)
        sys.exit(2)
