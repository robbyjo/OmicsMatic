#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both packaged parallel analyses with independent R calculations."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXAMPLE = "21fff945c2ccfa20a52403d679da552c517eb5d379f27ee1d663085894e60f25"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def verify(args):
    source = args.example.resolve()
    jar = args.jar.resolve()
    require(hashlib.sha256(source.read_bytes()).hexdigest() == EXAMPLE, "Wrong four-trait example")
    dest = args.out.resolve()
    dest.mkdir(parents=True)

    def run(cmd, expected=0):
        result = subprocess.run(cmd, cwd=dest, timeout=600, capture_output=True, text=True, errors="replace")
        require(result.returncode == expected, (cmd, result.returncode, result.stdout[-300:], result.stderr[-700:]))

    run([args.rscript, "--vanilla", "-e",
         'a=commandArgs(TRUE);source(a[1]);export_parallel(get(load(a[2])),"risk")',
         HERE / "export.R", source])
    base = [args.java, "-jar", jar, "study-stats", "genetic-parallel", "--input", "risk/S.tsv",
            "--no-config", "--no-log"]
    checks = {}
    versions = None
    for method in ("pca", "fa"):
        for covariance in ("full", "diagonal"):
            name = method + "-" + covariance
            d = dest / name
            cmd = base + ["--sampling", "risk/V.tsv", "--method", method, "--covariance", covariance,
                          "--replicates", "1000", "--percentile", "0.95", "--seed", "150519",
                          "--audit", "true", "--out", name]
            if method == "fa":
                cmd.extend(["--rscript", args.rscript])
            run(cmd)
            require(json.loads((d / "analysis-status.json").read_text())["exit_code"] == 0, name)
            run([args.rscript, "--vanilla", HERE / "reference.R", source, name])
            actual = (d / "versions.txt").read_text().splitlines()
            if versions is None:
                versions = actual
            require(actual == versions, actual)
            errors = {k: float(v) for k, v in rows(d / "reference.tsv")[0].items()}
            require(all(math.isfinite(v) for v in errors.values()), errors)
            for key in ("observed", "simulated", "cutoff", "difference", "smoothing"):
                tolerance = 1e-11
                require(errors.get(key, 0) <= tolerance, (name, key, errors))
            require(errors["mass_first"] == errors["first"] and errors["mass_last"] == errors["last"], errors)
            require(name != "pca-full" or errors["first"] == 1, "Check published risk-taking example")
            checks[name] = {"summary": rows(d / "summary.tsv")[0], "comparison": errors,
                            "eigenvalues": rows(d / "eigenvalues.tsv"),
                            "spectrum_count": len(rows(d / "simulated.tsv"))}

    exits = []
    for idx, (options, code) in enumerate([
            (["--method", "pca", "--sampling", "missing.tsv"], 3),
            (["--method", "fa", "--sampling", "risk/V.tsv"], 3),
            (["--method", "pca", "--sampling", "risk/S.tsv"], 2)]):
        name = "invalid-" + str(idx)
        run(base + options + ["--out", name], code)
        d = dest / name
        require(not list(d.glob("*.tsv")) and ("FAIL2" if code == 2 else "SKIP3") in
                (d / "WARNINGS.md").read_text(), name)
        exits.append(code)
    return {"example_sha256": EXAMPLE, "versions": versions, "checks": checks, "exit_checks": exits}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar", "example", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", required=True, help="Absolute path to Rscript with validation packages")
    print(json.dumps(verify(parser.parse_args()), indent=2))
