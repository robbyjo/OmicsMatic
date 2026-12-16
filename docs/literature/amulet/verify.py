#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the Java statistical stages against AMULET v1.1 on synthetic libraries."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

TAG = "f45d1c4acedce020c0857d21752cbdb535d693c8"
FILES = {
    "AMULET.py": "1728ddce9929bb2a4078efd7d63d54574714c15a74958e4d36c7a896b353c2e0",
    "peakoverlap.py": "fbedab64245abd665684969dc275bf2e3d3423e38d22844e68732bb924d89f2d",
}

# Capture intermediate statistics without editing the provider source.
CAPTURE = r'''
import json
import runpy
import sys
from pathlib import Path

script = Path(sys.argv[1])
sys.path.insert(0, str(script.parent))
sys.argv = sys.argv[1:]
state = runpy.run_path(str(script), run_name="__main__")
import numpy
import pandas
import scipy
import statsmodels

r = state["inferRepeats"](state["matrix"], state["unionoverlaps"], state["qvalrepthresh"])[2]
regions = [[int(row[1]), int(row[3]), float(row[4]), float(row[5])] for row in r]
counts = state["repfiltered_matrix"].sum(axis=0).astype(int).tolist()
print(json.dumps({"regions": regions, "counts": counts,
                  "versions": {p.__name__: p.__version__ for p in (numpy, pandas, scipy, statsmodels)}}))
'''


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    path.write_text("\n".join(rows) + "\n", encoding="utf8")


def profiles():
    # (cells, common entries per region, rare positive regions for each cell)
    a = [[i] for i in range(30) for _ in range(i % 5)] + [[28], [29]] * 16
    a.extend([list(range(30)), [2, 7, 9, 21, 14, 18, 16], [8, 18]])
    b = [[i] for i in range(15) for _ in range(7 + i % 3)] + [[5, 11]] * 8
    b.extend([[1, 6, 7], [3, 9]])
    return {"A": (30, a), "B": (15, b)}


def synthetic(path, n, regions):
    cells = ["cell_id\tnum_reads\tnum_overlaps\tbarcode"]
    overlaps = ["chr\tstart\tend\tcell_id\tmin\tmax\tstarts\tends"]
    for i in range(n):
        total = sum(i in members for members in regions)
        cells.append(f"C{i}\t{100 + total * 3}\t{total}\tBAR{i}")
    for j, members in enumerate(regions):
        x = (j+1)*100
        for i in members:
            overlaps.append(f"chr1\t{x}\t{x+9}\tC{i}\t3\t3\t{x-2},{x-1},{x},\t{x+9},{x+10},{x+11},")
    (path / "Overlaps.txt").write_text("\n".join(overlaps)+"\n", encoding="utf8")
    (path / "OverlapSummary.txt").write_text("\n".join(cells)+"\n", encoding="utf8")


def reference(args, path, n, regions, q, qrep):
    path.mkdir()
    synthetic(path, n, regions)
    command = [args.python, "-I", "-B", "-c", CAPTURE, args.work/"AMULET.py",
               path/"Overlaps.txt", path/"OverlapSummary.txt", path, "--q", str(q), "--qrep", str(qrep)]
    proc = subprocess.run(command, cwd=path, text=True, capture_output=True, timeout=180)
    (path / "reference.log").write_text(proc.stdout + proc.stderr, encoding="utf8")
    check(proc.returncode == 0, "Check the original AMULET dependencies and reference.log in " + str(path))
    result = json.loads(proc.stdout.splitlines()[-1])
    calls = (path / ("MultipletCellIds_" + str(q).split(".")[1] + ".txt")).read_text().splitlines()
    probs = table(path / "MultipletProbabilities.txt")
    check(len(probs) == len(result["counts"]) == n, "Provider cell count differs")
    check(len(result["regions"]) == len(regions), "Synthetic regions were merged unexpectedly")
    check([r["cell_id"] for r in probs if float(r["q-value"]) < q] == calls, "Provider calls differ")
    return result, probs, calls


def run(args):
    if args.receipt.exists():
        raise ValueError("Specify a new receipt file")
    args.work = args.work.resolve()
    args.jar = args.jar.resolve(strict=True)
    args.work.mkdir(parents=True)
    for name, sha in FILES.items():
        target = args.work / name
        if args.provider:
            payload = (args.provider / name).read_bytes()
        else:
            url = f"https://raw.githubusercontent.com/UcarLab/AMULET/{TAG}/{name}"
            with urlopen(url, timeout=45) as stream:
                payload = stream.read()
        check(hashlib.sha256(payload).hexdigest() == sha, "Use the original v1.1 " + name)
        target.write_bytes(payload)
    receipt = {"jar_sha256": digest(args.jar), "tool": "amulet", "study": "R021",
               "reference_commit": TAG, "sha256": FILES, "synthetic_only": True, "runs": []}
    inputs = profiles()
    cells = ["library\tcell_id\tbarcode"]
    matrix = ["library\tregion_id\tcell_id"]
    for lib, (n, regions) in inputs.items():
        cells.extend(f"{lib}\tC{i}\tBAR{i}" for i in range(n))
        for j, members in enumerate(regions):
            matrix.extend(f"{lib}\tR{j}\tC{i}" for i in members)
    write(args.work / "cells.tsv", cells)
    write(args.work / "matrix.tsv", matrix)

    def cli(path, expected, *options):
        command = [args.java, "-jar", args.jar, "amulet", *options, "--out", path, "--no-config", "--no-log"]
        proc = subprocess.run(command, cwd=args.work, text=True, capture_output=True, timeout=180)
        check(proc.returncode == expected, f"{path} returned {proc.returncode}. {proc.stderr}")
        status = json.loads((path/"analysis-status.json").read_text())
        check(status["exit_code"] == expected, "Incorrect status in " + str(path))
        if expected:
            label = {2: "FAIL2", 3: "SKIP3"}[expected]
            check(label in proc.stderr and label in (path/"WARNINGS.md").read_text(), "Missing recovery guidance")
            check(not list(path.glob("*.tsv")), "Failed analysis published results")

    for q, qrep in ((.01, .01), (.05, .001)):
        directory = args.work / ("q-" + str(q))
        directory.mkdir()
        summary = []
        errors = []
        expected_cells, expected_regions = [], []
        counts = ["library\tcell_id\tbarcode\tregions"]
        for lib, (n, regions) in inputs.items():
            r, probs, calls = reference(args, directory/lib, n, regions, q, qrep)
            receipt["versions"] = r["versions"]
            for j, (start, k, p, fdr) in enumerate(r["regions"]):
                check(start == (j+1)*100 and k == len(regions[j]), "Region order or occupancy differs")
                expected_regions.append((lib, f"R{j}", k, p, fdr, fdr < qrep))
            for row, k in zip(probs, r["counts"]):
                cell, barcode = row["cell_id"], row["barcode"]
                counts.append(f"{lib}\t{cell}\t{barcode}\t{k}")
                expected_cells.append((lib, cell, barcode, k, float(row["p-value"]),
                                       float(row["q-value"]), cell in calls))
            summary.append({"library": lib, "cells": n, "regions": len(regions),
                            "repeats": sum(row[3] < qrep for row in r["regions"]), "calls": calls})
        write(directory/"counts.tsv", counts)
        cli(directory/"score", 0, "score", "--cells", args.work/"cells.tsv", "--matrix", args.work/"matrix.tsv",
            "--q", str(q), "--qrep", str(qrep))
        cli(directory/"counts", 0, "counts", "--counts", directory/"counts.tsv", "--q", str(q))

        def compare(row, p, fdr):
            for field, target in (("p", p), ("q", fdr)):
                actual = float(row[field])
                check(math.isclose(actual, target, rel_tol=1e-10, abs_tol=1e-100), f"{row} differs from {target}")
                errors.append(abs(actual - target))

        rg = table(directory/"score"/"regions.tsv")
        check(len(rg) == len(expected_regions), "Region count mismatch")
        for row, (lib, region, k, p, fdr, repeat) in zip(rg, expected_regions):
            check((row["library"], row["region_id"], int(row["cells"]), row["repeat"]) ==
                  (lib, region, k, str(repeat).lower()), "Repeat result mismatch")
            compare(row, p, fdr)
        for mode in ("score", "counts"):
            rows = table(directory/mode/"multiplets.tsv")
            check(len(rows) == len(expected_cells), "Cell count mismatch")
            for row, (lib, cell, bc, k, p, fdr, call) in zip(rows, expected_cells):
                check((row["library"], row["cell_id"], row["barcode"], int(row["regions"]), row["multiplet"]) ==
                      (lib, cell, bc, k, str(call).lower()), "Cell call or filtered count differs")
                compare(row, p, fdr)
        receipt["runs"].append({"q": q, "qrep": qrep, "libraries": summary,
                                "max_abs_error": max(errors), "probabilities_checked": len(errors)})

    cli(args.work/"skip", 3, "counts", "--counts", args.work/"absent.tsv")
    write(args.work/"zero.tsv", ["library\tcell_id\tbarcode\tregions", "A\tc\tb\t0"])
    cli(args.work/"failed", 2, "counts", "--counts", args.work/"zero.tsv")
    receipt["exit_checks"] = {"missing": 3, "no_signal": 2}
    check(digest(args.jar) == receipt["jar_sha256"], "JAR changed")
    with args.receipt.open("x", encoding="utf8") as f:
        json.dump(receipt, f, indent=2)
        f.write("\n")
    print("PASS. Verified AMULET region and cell tests, both cutoffs, SKIP3 and FAIL2.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--receipt", required=True, type=Path)
    parser.add_argument("--provider", type=Path, help="Directory with both original Python files for offline checks")
    parser.add_argument("--python", default=sys.executable, help="Python interpreter with AMULET dependencies")
    run(parser.parse_args())
