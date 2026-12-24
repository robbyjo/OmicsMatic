# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged Java CLI against full ranked Scanpy tables, keyed within groups."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

COLUMNS = ("group", "names", "scores", "logfoldchanges", "pvals", "pvals_adj",
           "pct_nz_group", "pct_nz_reference")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def markers(path, absolute):
    rows = {}
    prev = {}
    with path.open(encoding="utf-8", newline="") as f:
        t = csv.DictReader(f, delimiter="\t")
        if tuple(t.fieldnames) != COLUMNS:
            raise ValueError(f"Wrong columns in {path}")
        for row in t:
            g = row["group"]
            key = g, row["names"]
            values = {k: float(row[k]) for k in COLUMNS[2:]}
            if key in rows or None in row or not all(map(math.isfinite, values.values())):
                raise ValueError(f"Invalid marker {key} in {path}")
            score = values["scores"]
            if absolute:
                score = abs(score)
            if score > prev.get(g, math.inf):
                raise ValueError(f"Incorrect ranking at {key} in {path}")
            prev[g] = score
            rows[key] = values
    return rows


def check(ref, rows):
    if ref.keys() != rows.keys():
        raise ValueError("Gene or group mismatch")
    maxima = {k: 0 for k in COLUMNS[2:]}
    calls = {}
    for key, expected in ref.items():
        for field, x in expected.items():
            y = rows[key][field]
            maxima[field] = max(maxima[field], abs(x-y))
            if field in ("pvals", "pvals_adj"):
                ok = math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-300)
            elif field == "logfoldchanges":
                ok = math.isclose(x, y, rel_tol=1e-7, abs_tol=1e-12)
            else:
                ok = x == y
            if not ok:
                raise ValueError(f"{key} {field} expected {x}, found {y}")
        if (expected["pvals_adj"] < .05) != (rows[key]["pvals_adj"] < .05):
            raise ValueError(f"Inconsistent adjusted decision for {key}")
        calls[key[0]] = calls.get(key[0], 0) + int(expected["pvals_adj"] < .05)
    return dict(rows=len(rows), adjusted_below_005=calls, max_abs_difference=maxima)


def compare(args, case, size):
    folder = args.reference / case
    flags = read(folder / "args.json")
    absolute = "--rankby-abs" in flags
    expected = markers(folder / "expected.tsv", absolute)
    if len(expected) != size:
        raise ValueError(f"Incomplete reference for {case}")
    outputs = {}
    for fmt in ("tsv", "mtx"):
        dest = args.out / (case + "-" + fmt)
        cmd = [args.java, "-jar", args.jar, "scanpy-tools", "wilcoxon",
               "--matrix", folder / ("matrix." + fmt), "--cells", folder / "cells.tsv",
               "--out", dest, *flags]
        if fmt == "mtx":
            cmd += ["--genes", folder / "genes.tsv"]
        subprocess.run(cmd, check=True)
        if read(dest / "analysis-status.json")["exit_code"] != 0:
            raise ValueError(f"Unsuccessful {case} {fmt}")
        if "donor" not in (dest / "WARNINGS.md").read_text(encoding="utf-8"):
            raise ValueError("Missing replication warning")
        outputs[fmt] = dest / "results/markers.tsv"
    if outputs["tsv"].read_bytes() != outputs["mtx"].read_bytes():
        raise ValueError(f"Dense vs sparse difference for {case}")
    rows = markers(outputs["tsv"], absolute)
    result = check(expected, rows)
    result["dense_sparse_identical"] = True
    result["flags"] = flags
    if case == "archived":
        official = markers(folder / "archived.tsv", False)
        result["stored_control"] = check(official, rows)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    meta = read(args.reference / "meta.json")
    files = {f.relative_to(args.reference).as_posix(): digest(f)
             for f in args.reference.glob("*/*") if f.is_file()}
    if files != meta["files_sha256"]:
        raise ValueError("Reference files have changed")
    cases = dict(archived=240, named=8, subset=8, base2=24)
    version = meta["versions"]["scanpy"]
    if version == "1.13.0":
        cases.update(arithmetic=8, pbmc=765)
    elif version not in {"1.10.4", "1.9.1"}:
        raise ValueError("Unexpected Scanpy version")
    results = {name: compare(args, name, n) for name, n in cases.items()}
    report = dict(cases=results, rows=sum(cases.values()), versions=meta["versions"],
                  python=meta["python"], sources_sha256=meta["sources_sha256"],
                  reference_manifest_sha256=digest(args.reference / "meta.json"))
    (args.out / "comparison.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n",
                                              encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
