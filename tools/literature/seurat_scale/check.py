#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java scaling with reference.R and an archived original Seurat workflow."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

import archived

CASES = ("raw-scale", "cycle", "technical", "split", "shift", "aliased", "center-only", "rms", "pbmc")
TOLERANCE = 1e-9


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def compare(expected, actual, columns=None):
    left, right = rows(expected), rows(actual)
    n = len(left[0]) if columns is None else columns
    require(left[0][0] == "cell" and left[0][:n] == right[0][:n], f"Different feature order in {actual}")
    require(len(left) == len(right) > 1 and n > 1, f"Different cell count in {actual}")
    maximum = 0
    for a, b in zip(left[1:], right[1:]):
        require(len(a) == len(left[0]) and len(b) == len(right[0]) and a[0] == b[0],
                f"Different cell or row width in {actual}")
        if columns is None:
            require(len(b) == n, f"Unexpected feature count in {actual}")
        for j in range(1, n):
            error = abs(float(a[j]) - float(b[j]))
            require(math.isfinite(error) and error <= TOLERANCE,
                    f"Mismatch in {actual}, row {a[0]}, field {left[0][j]}, error {error}")
            maximum = max(maximum, error)
    return dict(cells=len(left)-1, features=n-1, values=(len(left)-1)*(n-1), maximum_absolute_error=maximum)


def invoke(cmd, cwd, log, code=0):
    with log.open("xb") as output:
        p = subprocess.run(cmd, cwd=cwd, stdin=subprocess.DEVNULL, stdout=output, stderr=subprocess.STDOUT,
                           timeout=180, check=False)
    if p.returncode != code:
        raise RuntimeError(f"Exit {p.returncode}. See {log}\n" + log.read_text("utf-8", errors="replace")[-1800:])


def check(java, jar, controls, out):
    out.mkdir(parents=True, exist_ok=False)
    cmd = [java, "-jar", jar]
    scale = [*cmd, "seurat-groups", "scale"]
    results = {}
    for case in CASES:
        folder = controls/case
        flags = (folder/"flags").read_text(encoding="utf-8").splitlines()
        dest = out/case
        invoke([*scale, *flags, "--out", dest], folder, out/(case+".console"))
        scaled = compare(folder/"expected.tsv", dest/"scaled.tsv")
        residuals = compare(folder/"residuals.tsv", dest/"residuals.tsv")
        models = rows(dest/"models.tsv")
        require(len(models) == (5 if case == "split" else 2), case)
        require(sum(int(r[1]) for r in models[1:]) == scaled["cells"], case)
        require(all(int(r[1]) - int(r[3]) == int(r[4]) > 0 for r in models[1:]), case)
        if case == "aliased":
            require(models[1][2:4] == ["4", "3"], "Unexpected rank")
            require("Rank-deficient" in (dest/"WARNINGS.md").read_text("utf-8"), "Missing rank warning")
            aliased = [r for r in rows(dest/"coefficients.tsv")[1:] if r[-1] == "NA"]
            require(len(aliased) == scaled["features"] and all(r[2] == "twice" for r in aliased),
                    "Incorrect alias identity")
        results[case] = dict(scaled=scaled, residuals=residuals, models=models[1:])

    folder = controls/"score-to-scale"
    invoke([*cmd, "seurat-module", "cycle", "--expression", "genes.tsv", "--modules", "phases.tsv",
            "--nbin", "6", "--ctrl", "8", "--seed", "1", "--out", out/"phase"], folder, out/"phase.console")
    metadata = out/"phase/scores.tsv"
    cycle = compare(folder/"scores.tsv", metadata, 3)
    expected, actual = rows(folder/"scores.tsv"), rows(metadata)
    require([r[3] for r in expected[1:]] == [r[3] for r in actual[1:]], "Phase calls differ")
    invoke([*scale, "--expression", "expression.tsv", "--metadata", metadata, "--regress", "S.Score,G2M.Score",
            "--out", out/"adjusted"], folder, out/"adjusted.console")
    adjusted = compare(folder/"expected.tsv", out/"adjusted/scaled.tsv")
    for name, code, arg in [("missing",3,["--expression","absent.tsv"]),
                             ("bad",2,["--expression","expression.tsv","--metadata",metadata,"--regress","absent"])]:
        dest = out/name
        invoke([*scale, *arg, "--out", dest], folder, out/(name+".console"), code)
        warning = "SKIP3" if code == 3 else "FAIL2"
        require(warning in (dest/"WARNINGS.md").read_text("utf-8") and not list(dest.glob("*.tsv")),
                f"Expected {warning} without output tables")
    return dict(reference=results, score_to_scale=dict(scores=cycle, matched_phases=cycle["cells"], scaled=adjusted),
                archived=archived.check(java, jar, out/"archived"), missing_input_exit=3, invalid_input_exit=2,
                tolerance=TOLERANCE, generator_sha256=hashlib.sha256(Path(__file__).with_name("reference.R").read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java","jar","controls","out"):
        parser.add_argument("--"+option,type=Path,required=True)
    args = parser.parse_args()
    report = check(args.java.resolve(),args.jar.resolve(),args.controls.resolve(),args.out.resolve())
    (args.out/"checks.json").write_bytes((json.dumps(report,indent=2)+"\n").encode())
    print(report["score_to_scale"], report["archived"])
