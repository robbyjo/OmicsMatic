#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise a large, synthetic two-panel Hsq without an annotation-overlap calculation."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from panels import ABS, REL, COMMIT, check_source, digest, read, require

ROWS, COLUMNS, BASE, BLOCKS, SEED = 220000, 59, 53, 50, 182


def compare(path, java, jar, reg, np):
    rng = np.random.default_rng(SEED)
    scores = rng.integers(1, 21, size=(ROWS, COLUMNS))
    weights = rng.integers(1, 30, size=(ROWS, 1))
    n = rng.integers(35000, 80000, size=(ROWS, 1))
    m = rng.integers(50000, 200000, size=(1, COLUMNS))
    z = rng.normal(size=(ROWS, 1)) * np.sqrt(1 + n * scores.mean(axis=1, keepdims=True) * 1e-6)
    require(np.max(z**2) < 80, "Unexpected chi-square filter")
    labels = []
    for group, (prefix, a, b) in enumerate([("base", 0, BASE), ("target", BASE, COLUMNS)]):
        names = [f"c{i}L2" for i in range(a, b)]
        labels.extend(f"{name}_{group}" for name in names)
        with (path / (prefix + ".l2.ldscore")).open("x", encoding="ascii") as f:
            f.write("CHR SNP BP " + " ".join(names) + "\n")
            for i, row in enumerate(scores[:, a:b], 1):
                f.write(f"1 rs{i} {i} " + " ".join(map(str, row.tolist())) + "\n")
        (path / (prefix + ".l2.M_5_50")).write_text("\t".join(map(str, m[0, a:b])) + "\n", "ascii")
    with (path / "wt.l2.ldscore").open("x", encoding="ascii") as w, \
            (path / "gwas.tsv").open("x", encoding="ascii") as g:
        w.write("CHR SNP BP L2\n")
        g.write("SNP Z N\n")
        for i, (weight, zi, ni) in enumerate(zip(weights[:, 0], z[:, 0], n[:, 0], strict=True), 1):
            w.write(f"1 rs{i} {i} {weight}\n")
            g.write(f"rs{i} {zi:.17g} {ni}\n")
    (path / "traits.tsv").write_text("trait\tfile\nsim\tgwas.tsv\n", "ascii")
    cmd = [java, "-Xmx1800m", "-jar", jar, "ldsc-tools", "partitioned", "--traits", "traits.tsv",
           "--ref-ld", "base,target", "--w-ld", "wt", "--n-blocks", str(BLOCKS), "--out", "fit",
           "--no-config", "--no-log"]
    proc = subprocess.run(cmd, cwd=path, capture_output=True, text=True, timeout=600)
    require(proc.returncode == 0, (proc.stderr + proc.stdout)[-1200:])
    fit = reg.Hsq(z**2, scores.astype(float), weights.astype(float), n.astype(float),
                  m.astype(float), n_blocks=BLOCKS, old_weights=True)
    out = path / "fit" / "trait-1"
    estimates, = read(path / "fit" / "estimates.tsv")
    require(int(estimates["retained"]) == ROWS, "Unexpected loss of rows")
    errors = []

    def check(row, field, expected):
        actual = float(row[field])
        require(math.isclose(actual, float(expected), rel_tol=REL, abs_tol=ABS),
                f"{field} differs: {actual} versus {expected}")
        errors.append(abs(actual - float(expected)))

    for key, expected in [("h2", fit.tot), ("se", fit.tot_se), ("intercept", fit.intercept),
                          ("intercept_se", fit.intercept_se)]:
        check(estimates, key, expected)
    coefficients = read(out / "coefficients.tsv")
    require([r["annotation"] for r in coefficients] == labels, "Unexpected column order")
    for i, row in enumerate(coefficients):
        check(row, "coefficient", fit.coef[i])
        check(row, "coefficient_se", fit.coef_se[i])
    deletes = read(out / "deletes.tsv")
    require(len(deletes) == BLOCKS, "Unexpected number of blocks")
    for i, row in enumerate(deletes):
        check(row, "intercept", fit.intercept_delete_values[i])
        for name, value in zip(labels, fit.part_delete_values[i], strict=True):
            check(row, name, value)
    return dict(synthetic=True, rows=ROWS, baseline=BASE, targets=COLUMNS-BASE, blocks=BLOCKS, seed=SEED,
                checked_numbers=len(errors), maximum_absolute_error=max(errors), source_revision=COMMIT,
                h2=float(estimates["h2"]), se=float(estimates["se"]), java_heap_limit="1800m",
                absolute_tolerance=ABS, relative_tolerance=REL)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--ldsc", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    args = ap.parse_args()
    java = shutil.which(args.java)
    if not java:
        raise FileNotFoundError(args.java)
    root, jar = args.ldsc.resolve(strict=True), args.jar.resolve(strict=True)
    check_source(root)
    checksum = digest(jar)
    sys.path.insert(0, str(root))
    from ldscore import regressions
    import numpy as np
    require(Path(regressions.__file__).resolve() == root / "ldscore" / "regressions.py", "Unexpected Hsq module")
    with tempfile.TemporaryDirectory(prefix="wide-hsq-") as temp:
        report = compare(Path(temp), Path(java).resolve(), jar, regressions, np)
    check_source(root)
    require(digest(jar) == checksum, "JAR changed during check")
    report.update(jar_sha256=checksum, verifier_sha256=digest(Path(__file__)))
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    try:
        main()
    except (ImportError, FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. {exc}. Restore the pinned sources, Java, JAR and dependencies.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ArithmeticError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Check the build, resources and source version and use a new report.", file=sys.stderr)
        sys.exit(2)
