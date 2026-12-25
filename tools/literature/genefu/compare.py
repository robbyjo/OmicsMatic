#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the original R PAM50 branch and compare a packaged Java classifier."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

MODELS = {
    "3f0826aa618e20eaa1364b8ac430c25541013bb2241e2fb05d9387eb38244684": "2.42.0",
    "888aac7afe8f2fadab068409e86f2b47424ad4783ba378d36b68c1e4cde9677a": "2.46.0",
}
CASES = ["boundary","constant","direct50","duplicates","infinite","low-overlap","nonpositive","subset","ties","too-missing","vdxs","zero"]
LABELS = ["Basal", "Her2", "LumA", "LumB", "Normal"]


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare_table(source, output, exact):
    left = rows(source)
    right = rows(output)
    assert left and len(left) == len(right), (source.name, len(left), len(right))
    delta = 0.0
    missing = infinite = values = 0
    for i, (a, b) in enumerate(zip(left, right)):
        for key, ref in a.items():
            got = b[key]
            location = source.parent.name, source.name, i, key
            if key in exact or key.startswith("crisp_"):
                assert ref == got, (location, ref, got)
            elif ref in {"NA", "NaN"}:
                assert got == "NA", (location, ref, got)
                missing += 1
            elif ref in {"Inf", "-Inf"}:
                assert got == ref, (location, ref, got)
                infinite += 1
            else:
                error = abs(float(ref) - float(got))
                assert error <= 1e-12, (location, ref, got, error)
                delta = max(delta, error)
                values += 1
    return dict(rows=len(left), finite=values, missing=missing, infinite=infinite,
                max_abs_difference=delta)


def run(args, case, target):
    cmd = [args.java, "-jar", args.jar, "genefu", "--expression", case / "expression.tsv",
           "--model", args.model, "--out", target]
    if (case / "mapping.tsv").exists():
        cmd.extend(["--mapping", case / "mapping.tsv"])
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    assert result.returncode == 0, (case.name, result.stdout, result.stderr)
    checks = {}
    for table, suffix, exact in [
            ("predictions", "", ["sample", "raw_subtype"]),
            ("profiles", "-profiles", ["feature"]),
            ("mapping", "-mapping", ["probe", "probe.centroids"])]:
        checks[table] = compare_table(case / f"expected{suffix}.tsv", target / f"{table}.tsv", exact)
    assert len(rows(target / "profiles.tsv")) == len(rows(target / "mapping.tsv"))
    actual = rows(target / "predictions.tsv")
    for r in actual:
        assigned = any(int(r["crisp_" + cl]) for cl in LABELS)
        if assigned:
            assert r["status"] == "OK" and r["subtype"] == r["raw_subtype"] != "NA"
        else:
            assert r["status"] == "NO_RESULT" and r["subtype"] == "NA"
            assert "NO_RESULT" in result.stderr and "NO_RESULT" in (target / "WARNINGS.md").read_text()
    checks["subtypes"] = dict(sorted(collections.Counter(r["subtype"] for r in actual).items()))
    if case.name == "vdxs":
        assert checks["subtypes"] == dict(Basal=50, Her2=22, LumA=55, LumB=19, Normal=4)
        assert checks["mapping"]["rows"] == 32
    return checks


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--model", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    args = p.parse_args()
    digest = hashlib.sha256(args.model.read_bytes()).hexdigest()
    if digest not in MODELS:
        p.error("Check the source archive SHA-256 against the guide.")
    reference = Path(__file__).with_name("reference.R")
    with tempfile.TemporaryDirectory(prefix="genefu-") as path:
        work = Path(path)
        ref = work / "reference"
        subprocess.run([args.rscript, "--vanilla", reference, args.model, ref], check=True, timeout=180)
        assert sorted(q.name for q in ref.iterdir()) == CASES
        cases = {name: run(args, ref / name, work / name) for name in CASES}
        assert sum(c["predictions"]["rows"] for c in cases.values()) == 363
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(dict(genefu=MODELS[digest], archive_sha256=digest, cases=cases), stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
