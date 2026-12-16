# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare all paired droplet fields and thresholds to a separately installed R package."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path, key):
    with path.open(encoding="utf-8", newline="") as f:
        data = list(csv.DictReader(f, delimiter="\t"))
    indexed = {row[key]: row for row in data}
    if not data or len(indexed) != len(data):
        raise ValueError(f"Empty or duplicate {key} in {path}")
    return indexed


def check(observed, expected, field):
    if "NA" in (observed, expected):
        ok = observed == expected
    else:
        ok = math.isclose(float(observed), float(expected), abs_tol=1e-13, rel_tol=1e-12)
    if not ok:
        raise ValueError(f"{field} mismatch {observed} vs {expected}")


def compare(work):
    out = work / "out"
    reference = table(work / "reference.tsv", "Row.names")
    values = table(out / "droplets.tsv", "barcode")
    calls = table(out / "calls.tsv", "barcode")
    if len(reference) != 550 or reference.keys() != values.keys() or values.keys() != calls.keys():
        raise ValueError("Barcode mismatch")
    called = 0
    high = 0
    limited = 0
    for name, expected in reference.items():
        observed = values[name]
        fields = expected.keys() - {"Row.names", "called"}
        if len(fields) != 17 or fields != observed.keys() - {"barcode"}:
            raise ValueError("Unexpected output fields")
        for field in fields:
            check(observed[field], expected[field], field)
        if expected["called"].lower() != calls[name]["called"]:
            raise ValueError(f"Different call for {name}")
        check(calls[name]["FDR_multi"], expected["FDR_multi"], "call FDR")
        called += expected["called"] == "TRUE"
        high += expected["above_ambiguous"] == "1"
        limited += "1" in (expected["Limited_RNA"], expected["Limited_chromatin"])
    if not 0 < high < called < len(reference) or not limited:
        raise ValueError("Expected forced, statistical, rejected and limited calls")
    thresholds = table(work / "metadata.tsv", "parameter")
    fitted = table(out / "thresholds.tsv", "parameter")
    if len(thresholds) != 8 or thresholds.keys() != fitted.keys():
        raise ValueError("Threshold schema mismatch")
    for key in thresholds:
        check(fitted[key]["value"], thresholds[key]["value"], key)
    return dict(droplets=len(values), numeric_fields_per_droplet=len(fields), thresholds=len(fitted),
                called=called, above_ambiguous=high, monte_carlo_limited=limited,
                versions={k: r["version"] for k, r in table(out / "versions.tsv", "package").items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "source-file", "work", "receipt"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    source = args.source_file.resolve()
    if sha(source) != "77b280ec9ca88fe684de7311d912f506085aa0621020c4678adab7732e62b672":
        raise ValueError("Expected the first_release archive in emptydropmultiome.md")
    if args.receipt.exists():
        raise FileExistsError(args.receipt)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    ref = Path(__file__).resolve().with_name("reference.R")
    java, jar, rscript = (str(p.resolve()) for p in (args.java, args.jar, args.rscript))
    subprocess.run([rscript, "--vanilla", str(ref)], cwd=work, check=True, timeout=300)
    cmd = [java, "-jar", jar, "emptydropmultiome", "call", "--rna", "rna.tsv",
           "--atac", "atac.tsv", "--rscript", rscript, "--seed", "872", "--niter-rna", "512",
           "--niter-atac", "512", "--fdr", "0.05", "--no-config", "--no-log"]
    for scenario, code in [("missing", 3), ("out", 0)]:
        run = subprocess.run([*cmd, "--source-file", str(source) if not code else "absent.tar.gz",
                              "--out", scenario], cwd=work, timeout=300)
        output = work / scenario
        status = json.loads((output / "analysis-status.json").read_text())
        warning = (output / "WARNINGS.md").read_text(encoding="utf-8")
        if run.returncode != code or status["exit_code"] != code:
            raise ValueError(f"{scenario} exited {run.returncode} with {status}")
        if code and ("SKIP3" not in warning or (output / "calls.tsv").exists()):
            raise ValueError("Missing provider must skip without producing calls")
        if not code and ("0.0.0.9000" not in warning or "Monte Carlo" not in warning):
            raise ValueError("Missing interpretation warnings")
    report = dict(status="passed", jar_sha256=sha(args.jar), source_sha256=sha(source),
                  fixture_sha256=sha(ref), verifier_sha256=sha(Path(__file__)),
                  missing_source_exit=3, **compare(work))
    args.receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
