#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate independent controls from pinned upstream files and compare two Java commands."""
import argparse
import csv
import hashlib
from itertools import zip_longest
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

PINS = {
    "bacon.dll": "3a279bf99d9eda23e17f3fa1ddb5034b5864eecc1d85e84c1deb1483b4af681a",
    "bacon/R/BaconClass.R": "3ed0d6fa96ef6717f7cda7441e066aae48eea8a9a124f1665f1b1fa231e7dd6d",
    "bacon/R/BaconMethods.R": "1b6e1af417f4aed58e5c013f55ec8f09eca2c07a33c365aac37c985d68a978e7",
    "bacon/R/bacon.R": "9c3307544d0b241a8fea679dac82058012f43eacd061d333e761905768fedd28",
    "smoke/R/SSc.R": "1e5d9c094b815a29c08ce34e6ea3787b35096526252149bcc5f2c94c01a8658c",
    "smoke/R/epismoker.R": "d0142873709911b41d037962c3e5b9a6402a2cdcce869bedf72cc99392c442d0",
    "smoke/inst/extdata/Illig_data.tsv": "69cf8bfc5e73cc531b0e18cb45c832eb2e2c564ab581ba5bf842abfbc1c84760",
    "smoke/data/Illig_data.RData": "8eb1f00dc7318515f1c2e319c477348316ce0e95d1321be03a9529cff7b49deb",
    "smoke/data/dummyBetaData.rda": "140d5b01073b8900e990a3e04b644f9dad2db5100a6fc4e70e48e35a5cc20c97"
}
SCRIPTS = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checked_table(expected, actual, rows):
    maxima = {}
    with expected.open(encoding="utf-8", newline="") as a, actual.open(encoding="utf-8", newline="") as b:
        left, right = (csv.reader(f, delimiter="\t") for f in (a, b))
        names = next(left)
        if names != next(right):
            raise ValueError(f"{actual} has an unexpected header")
        n = 0
        for n, (x, y) in enumerate(zip_longest(left, right), 1):
            if x is None or y is None or len(x) != len(names) or len(y) != len(names):
                raise ValueError(f"{actual} has inconsistent dimensions at row {n}")
            for k, r, j in zip(names, x, y):
                if k in {"id", "sample", "mode", "iteration", "n", "used", "significant",
                         "missing_values", "matched_probes"} or "NA" in (r, j):
                    if r != j:
                        raise ValueError(f"{actual} row {n} {k} expected {r}, found {j}")
                else:
                    u, v = float(r), float(j)
                    tolerance = 0 if k == "P_INF" else 2e-12
                    if not (math.isfinite(u) and math.isfinite(v) and
                            math.isclose(u, v, abs_tol=tolerance, rel_tol=2e-11)):
                        raise ValueError(f"{actual} row {n} {k} expected {u}, found {v}")
                    maxima[k] = max(maxima.get(k, 0), abs(u - v))
        if n != rows:
            raise ValueError(f"{actual} expected {rows} rows, found {n}")
    return dict(rows=n, max_absolute_difference=maxima, reference_sha256=sha(expected), java_sha256=sha(actual))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path)
    parser.add_argument("jar", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    root, jar, out = (p.resolve() for p in (args.sources, args.jar, args.out))
    if not args.jar.is_file() or not shutil.which(args.rscript) or not shutil.which(args.java):
        sys.exit("SKIP3. Supply a built JAR, --rscript and --java. See docs/literature/ewas.md.")
    for path, expected in PINS.items():
        if not (root / path).is_file():
            sys.exit(f"SKIP3. Restore {path} as described in docs/literature/ewas.md.")
        if sha(root / path) != expected:
            raise ValueError(f"Unexpected {path} checksum. Restore the pinned release")
    out.mkdir()
    ref = out / "reference"
    script = SCRIPTS / "reference.R"
    subprocess.run([args.rscript, "--vanilla", script, ref], cwd=root, check=True,
                   env=dict(os.environ, LANG="C", LC_ALL="C"))
    controls = {}
    for name, n, iterations in (("binned", 4000, 5000), ("unbinned", 150, 100),
                                ("dummy", 6, 0), ("full", 3, 0), ("partial", 3, 0)):
        oracle, dest = ref / name, out / name
        if iterations:
            options = ["bacon", "--input", oracle / "input.tsv", "--seed", "173"]
            if name == "unbinned":
                options += ["--iterations", "100", "--burnin", "30", "--bins", "none"]
            checks = {"trace": iterations, "fit": 1, "adjusted": n}
        else:
            options = ["epismoker", "--beta", oracle / "beta.tsv",
                       "--reference", root / "smoke/inst/extdata/Illig_data.tsv"]
            checks = {"scores": n}
        subprocess.run([args.java, "-jar", jar, *options, "--out", dest, "--no-config"],
                       cwd=out, check=True)
        controls[name] = {k: checked_table(oracle / (k + ".tsv"), dest / (k + ".tsv"), rows)
                          for k, rows in checks.items()}
    result = dict(status="PASS", sources=PINS, reference_sha256=sha(script), controls=controls,
                  reference_tables={p.relative_to(ref).as_posix(): sha(p) for p in sorted(ref.rglob("*.tsv"))})
    with (out / "summary.json").open("x", encoding="utf-8") as target:
        json.dump(result, target, indent=2, allow_nan=False)
        target.write("\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, StopIteration, csv.Error, subprocess.CalledProcessError) as error:
        sys.exit(f"FAIL2. {error}. Inspect the controls, check versions and retry in a new directory.")
