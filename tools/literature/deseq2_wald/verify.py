#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a packaged Java Wald implementation against actual DESeq2 1.52.0 results."""
import argparse
import csv
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import tempfile

REFERENCE = Path(__file__).with_name("reference.R")
COLUMNS = "gene baseMean log2FoldChange lfcSE stat pvalue padj".split()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def run(command, dest, options, expected=0):
    proc = subprocess.run([*command, *options, "--out", dest, "--no-config", "--no-log"],
                          capture_output=True, text=True, errors="replace")
    require(proc.returncode == expected, f"Unexpected exit {proc.returncode} {proc.stderr[-650:]}")
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == expected, "Wrong status")
    if expected:
        require(not any(dest.glob("*.tsv")), "Invalid analysis exposed tables")
        text = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        require(("SKIP3" if expected == 3 else "FAIL2") in text, "No persistent remediation")


def table(path, header=COLUMNS):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(next(rows) == header, f"Wrong header in {path.name}")
        data = list(rows)
        require(all(len(r) == len(header) for r in data), "Ragged output")
        return data


def compare(ref, dest, spec):
    actual = table(dest / "results.tsv")
    require(len(ref) == len(actual) and len(ref) > 0, "Row count")
    missing = {"pvalue": 0, "padj": 0}
    worst = dict(stat=0.0, pvalue=0.0, padj=0.0)
    for i, (a, b) in enumerate(zip(ref, actual), 2):
        require(a[0] == b[0], f"Identifier/order changed at {i}")
        for j, field in enumerate(COLUMNS[1:], 1):
            x, y = a[j], b[j]
            if {x, y} & {"NA", "NaN"}:
                require(x == y, f"{spec['output']} {i} {field} missingness")
                if field in missing:
                    missing[field] += 1
                continue
            x, y = float(x), float(y)
            require(math.isfinite(x) and math.isfinite(y), f"{field} is nonfinite at {i}")
            if j < 4:
                require(x == y, f"{field} changed at {i}")
            else:
                worst[field] = max(worst[field], abs(x-y))
                require(math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-13),
                        f"{spec['output']} {i} {field} expected {x}, found {y}")
    expected_ids = [r[0] for r in ref if r[6] not in ("NA", "NaN") and float(r[6]) < float(spec["alpha"])]
    selected = table(dest / "selected.tsv")
    require([r[0] for r in selected] == expected_ids, "Selection differs from DESeq2")
    require((dest / "filter.tsv").exists() == (spec["filtering"] == "TRUE"), "Unexpected filter state")
    if spec["filtering"] == "TRUE":
        curve = table(dest / "filter.tsv", "theta baseMean rejections smoothed selected".split())
        require(len(curve) == 50 and sum(r[4] == "true" for r in curve) == 1, "Invalid filter curve")
        require(next(int(r[2]) for r in curve if r[4] == "true") == len(selected), "Filter decision")
    audit = table(dest / "audit.tsv", "gene status independently_filtered selected".split())
    require([r[0] for r in audit] == [r[0] for r in ref], "Incomplete audit")
    require([r[0] for r in audit if r[3] == "true"] == expected_ids, "Inconsistent audit")
    if spec["input"] == "t.tsv":
        require(audit[1][1] == "SOURCE_P_MISSING" and actual[1][5:] == ["NA", "NA"], "Lost Cook exclusion")
    return dict(rows=len(actual), selected=len(selected), missing=missing, max_abs=worst)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "controls", "report"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report path")
    digest = sha(args.jar)
    command = [args.java, "-jar", args.jar, "deseq2-tools", "wald"]
    folder = args.controls
    plan = table(folder / "manifest.tsv", "input output alternative threshold filtering alpha".split())
    fields = "input output alternative threshold filtering alpha".split()
    expected = set(product(("normal.tsv", "t.tsv"),
                           ("greaterAbs", "greaterAbs2014", "greaterAbsUPSHOT", "lessAbs", "greater", "less"),
                           ("0", "0.75"), ("TRUE", "FALSE"), ("0.05", "0.1")))
    expected = {x for x in expected if not (x[0] == "t.tsv" and x[1] == "greaterAbsUPSHOT")
                and not (x[1] == "lessAbs" and x[2] == "0")}
    require(len(plan) == 80 and {(a, *others) for a, _, *others in plan} == expected, "Incomplete or duplicate trials")
    hashes = {p.name: sha(p) for p in folder.glob("*.tsv")}
    checks = {}
    with tempfile.TemporaryDirectory(prefix="deseq2-wald-") as temp:
        root = Path(temp)
        for i, row in enumerate(plan):
            spec = dict(zip(fields, row))
            name = spec["output"]
            require(name in hashes and name not in checks, "Invalid or duplicate output")
            options = ["--input", folder / spec["input"], "--lfc-threshold", spec["threshold"],
                       "--alternative", spec["alternative"], "--filtering", spec["filtering"].lower(),
                       "--alpha", spec["alpha"], "--recompute", "true"]
            dest = root / str(i)
            run(command, dest, options)
            checks[name] = dict(spec=spec, **compare(table(folder / name), dest, spec))
        # A late duplicate must withhold results, and a nonexistent fit must skip.
        bad = root / "duplicate.tsv"
        lines = (folder / "normal.tsv").read_bytes().splitlines()
        bad.write_bytes(b"\n".join([*lines, lines[-1]]) + b"\n")
        run(command, root / "bad", ["--input", bad], 2)
        run(command, root / "absent", ["--input", root / "absent.tsv"], 3)
    require(digest == sha(args.jar) and hashes == {p.name: sha(p) for p in folder.glob("*.tsv")},
            "Validation inputs changed")
    report = dict(jar_sha256=digest, verifier_sha256=sha(Path(__file__)), generator_sha256=sha(REFERENCE),
                  controls_sha256=hashes, compared_rows=sum(v["rows"] for v in checks.values()),
                  max_abs={f: max(v["max_abs"][f] for v in checks.values()) for f in ("stat", "pvalue", "padj")},
                  trials=checks, failure_exit_checks=[2, 3])
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print(len(checks), "trials", report["compared_rows"], "rows", report["max_abs"])


if __name__ == "__main__":
    main()
