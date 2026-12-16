#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Numerical comparison with STEP13 author functions on synthetic observations only."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import urllib.request

HERE = Path(__file__).resolve().parent
REV = "088fed14499626694aec303f6924164674c54a3a"
BASE = "https://raw.githubusercontent.com/fabiana1rossi/coTWAS/" + REV + "/STEP13.coTWAS_Analysis/"
SCRIPTS = {
    "2.PGC_TWAS_Analyses.R": "91552a6a9214626d2e5b7f29d118d517b4d30f9c36a3f0e61f47bec9f9f50239",
    "3.coTWAS_output.processing.R": "ca4a6650165b80c66a1cfe1a49c581e4a56ad6d0441630271a3aa9e66c49bebb",
}
INPUTS = ["samples.tsv", "models.tsv", "predictions.tsv", "sites.tsv", "meta.tsv", "versions.tsv"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def table(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def compare(name, data, result):
    ref, obs = table(data / name), table(result / name)
    check(len(ref) == len(obs) == (183 if name == "sites.tsv" else 11), name + " row count")
    errors = {}
    numeric = 0
    for i, (x, y) in enumerate(zip(ref, obs)):
        for k, v in x.items():
            label = f"{name} row {i + 1}, {k}, expected {v}, found {y[k]}"
            if v == ".":
                check(y[k] == "NA", label)
            elif k in ("tissue", "gene", "site", "model", "screen", "df", "sites", "n", "stouffer_sites"):
                check(v == y[k], label)
            else:
                u, t = float(v), float(y[k])
                check(math.isfinite(u) and math.isfinite(t), label)
                check(math.isclose(u, t, rel_tol=1e-8, abs_tol=1e-10 if abs(u) > 1e-8 else 0), label)
                numeric += 1
                errors[k] = max(errors.get(k, 0), abs(u - t))
    return dict(rows=len(ref), numbers=numeric, max_abs_error=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--reuse", type=Path, help="Use previously generated, hash-verified reference tables")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    data = args.reuse or args.work
    if args.reuse:
        baseline = json.loads((HERE / "R015-RESULTS.json").read_text(encoding="utf8"))
        for name in INPUTS:
            check(digest(data / name) == baseline["reference_tables"][name], "Changed reference " + name)
    else:
        for name, expected in SCRIPTS.items():
            with urllib.request.urlopen(BASE + name, timeout=90) as handle:
                (data / name).write_bytes(handle.read())
            check(digest(data / name) == expected, "Changed upstream script " + name)
        subprocess.run([args.rscript, "--vanilla", HERE / "reference.R", *SCRIPTS],
                       cwd=data, check=True)
    result = args.work / "java"
    command = [args.java, "-jar", args.jar, "cotwas", "--no-config", "--no-log",
               "--samples", data / "samples.tsv", "--input", data / "predictions.tsv",
               "--models", data / "models.tsv", "--out", result]
    subprocess.run(command, check=True)
    check((result / "WARNINGS.md").exists(), "Missing screen warnings")
    summary = {"jar_sha256": digest(args.jar), "upstream": REV,
               "reference_tables": {name: digest(data / name) for name in INPUTS},
               "comparisons": {name: compare(name, data, result) for name in ("sites.tsv", "meta.tsv")}}
    for label, filename, status in [("missing", "absent.tsv", 3), ("invalid", "samples.tsv", 2)]:
        out = args.work / label
        test = command.copy()
        test[test.index("--input") + 1] = data / filename
        test[-1] = out
        check(subprocess.run(test).returncode == status, "Incorrect " + label + " status")
        check(("SKIP3" if status == 3 else "FAIL2") in (out / "WARNINGS.md").read_text(encoding="utf8"),
              "Missing warning " + label)
        check(not any((out / name).exists() for name in ("sites.tsv", "meta.tsv")), "Partial results")
    summary["diagnostics"] = {"missing": 3, "invalid": 2}
    with args.receipt.open("x", encoding="utf8") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print("Compared 183 site models and 11 tissue-gene summaries. SKIP3 and FAIL2 passed.")


if __name__ == "__main__":
    main()
