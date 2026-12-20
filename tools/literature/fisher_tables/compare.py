#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify study-stats fisher-table with integer counts and R stats::fisher.test.

Python 3.11+. All controls are synthetic. The R comparison includes a 2 x 2
case just inside the relative tolerance of the R two-sided probability test.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
import json
from math import comb, factorial, isfinite, log, prod
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory


HEADER = "TABLE ROWS COLUMNS N P LOG_P OBSERVED_P LOG_OBSERVED_P STATUS".split()
LARGE = ((23, 20, 22, 18, 19, 18), (17, 20, 18, 22, 21, 22))
NEAR = ((3163, 3161), (3163, 3163))
JAVA_TOL = 2e-11
R_TOL = 2e-10


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def multinomial(counts):
    return factorial(sum(counts)) // prod(factorial(n) for n in counts)


def vectors(total, caps):
    """All ways to distribute a row across the remaining column totals."""
    if len(caps) == 1:
        if 0 <= total <= caps[0]:
            yield (total,)
        return
    for x in range(max(0, total - sum(caps[1:])), min(caps[0], total) + 1):
        for tail in vectors(total - x, caps[1:]):
            yield (x, *tail)


def assignments(rows, cols):
    if len(rows) == 1:
        yield multinomial(cols)
        return
    for row in vectors(rows[0], cols):
        spare = tuple(a-b for a, b in zip(cols, row, strict=True))
        count = multinomial(row)
        for sub in assignments(rows[1:], spare):
            yield count * sub


def small_reference(matrix):
    # Distinct column labels assigned to fixed row slots give equally likely
    # microstates. Count them using multinomial coefficients in each row.
    cols = tuple(map(sum, zip(*matrix)))
    rows = tuple(map(sum, matrix))
    target = prod(map(multinomial, matrix))
    total = multinomial(cols)
    tail = mass = tables = 0
    for count in assignments(rows, cols):
        mass += count
        tables += 1
        if count <= target:
            tail += count
    require(mass == total and 0 < target <= tail, "Small-table mass check failed")
    return Fraction(tail, total), Fraction(target, total), tables


def ordered(total, remaining, low, high):
    """First-row allocations in sorted order, exploiting equal column margins."""
    if remaining == 1:
        if low <= total <= high:
            yield (total,)
        return
    for n in range(max(low, total - (remaining-1)*high), total//remaining + 1):
        for suffix in ordered(total - n, remaining - 1, n, high):
            yield (n, *suffix)


def large_reference():
    cap = 40
    require(tuple(map(sum, zip(*LARGE))) == (cap,)*6, "Changed large margins")
    choose = [comb(cap, n) for n in range(cap+1)]
    total = comb(240, 120)
    target = prod(choose[x] for x in LARGE[0])
    mass = tail = tables = classes = 0
    for row in ordered(120, 6, 0, cap):
        weight = prod(choose[x] for x in row)
        copies = multinomial(Counter(row).values())
        classes += 1
        tables += copies
        mass += weight*copies
        if weight <= target:
            tail += weight*copies
    require(mass == total and tables == 63738149, "Large-table multiplicity check failed")
    return (Fraction(tail, total), Fraction(target, total), tables), classes


def near_reference():
    # With x=3163 in the upper-left cell, the neighboring x-1 table is the
    # unique mode. Its probability exceeds the observed one by one part in
    # 10,004,568, just inside the 1e-7 tolerance in stats/R/fisher.test.R.
    a, b = NEAR[0]
    c, d = NEAR[1]
    up = Fraction(a*d, (b+1)*(c+1))
    past_mode = Fraction((a-1)*(d-1), (b+2)*(c+2))
    require(1 < up < 1+Fraction(1, 10**7) and up*past_mode < 1,
            "Expected exactly one table above the observed weight")
    observed = Fraction(comb(a+c, a)*comb(b+d, b), comb(a+b+c+d, a+b))
    return 1-up*observed, observed, min(a+b, a+c)-max(0, a-d)+1


def controls():
    rng = Random(20261220)
    matrices = {
        "classic": ((1, 9), (11, 3)),
        "diagonal": ((2, 0, 0), (0, 2, 0), (0, 0, 2)),
        "tied": ((3, 0, 1, 0), (0, 3, 0, 1)),
        "mode": ((3, 3, 3), (2, 2, 2)),
        "many_columns": ((1, 0, 3, 1, 0, 1, 2, 0), (0, 1, 0, 0, 2, 0, 1, 2)),
    }
    for r in range(2, 5):
        for c in range(2, 5):
            for k in range(3):
                cells = [[0]*c for _ in range(r)]
                for i in range(max(r, c)):
                    cells[i % r][i % c] += 1
                for _ in range(3+k):
                    cells[rng.randrange(r)][rng.randrange(c)] += 1
                matrices[f"sample_{r}_{c}_{k}"] = tuple(map(tuple, cells))
    cases = {}
    expected = {}
    for label, m in matrices.items():
        truth = small_reference(m)
        for suffix, matrix in (("", m), ("_mirror", m[::-1]),
                               ("_permute", tuple(row[1:]+row[:1] for row in m)),
                               ("_transpose", tuple(zip(*m)))):
            key = label + suffix
            cases[key] = matrix
            expected[key] = truth
    cases["large"] = LARGE
    expected["large"], classes = large_reference()
    cases["near"] = NEAR
    expected["near"] = near_reference()
    return cases, expected, classes


R_CODE = r"""
options(warn=2)
d <- read.delim(commandArgs(trailingOnly=TRUE)[1], colClasses="character",
                check.names=FALSE, quote="", comment.char="")
cat("R", as.character(getRversion()), "stats", as.character(packageVersion("stats")),
    sep="\t", fill=FALSE)
cat("\n")
for (id in unique(d$TABLE)) {
    v <- d[d$TABLE == id, ]
    nr <- length(unique(v$ROW))
    nc <- length(unique(v$COLUMN))
    m <- matrix(as.integer(v$COUNT), nr, nc, byrow=TRUE)
    fit <- stats::fisher.test(m, alternative="two.sided", conf.int=FALSE, hybrid=FALSE,
                              simulate.p.value=FALSE, workspace=2000000L)
    cat(id, sprintf("%.17g", fit$p.value), sep="\t")
    cat("\n")
}
"""


class Unavailable(Exception):
    pass


def run(cmd, folder, label):
    result = subprocess.run(cmd, cwd=folder, capture_output=True, text=True,
                            encoding="utf8", errors="replace", timeout=180)
    if result.returncode == 3:
        raise Unavailable(f"{label} skipped the analysis. Check runtime prerequisites.")
    require(result.returncode == 0,
            f"{label} exited {result.returncode}. {result.stderr[-700:]}")
    return result.stdout


def calculate(folder, cases, java, jar, rscript):
    data = folder/"counts.tsv"
    with data.open("x", encoding="utf8", newline="\n") as f:
        f.write("TABLE\tROW\tCOLUMN\tCOUNT\n")
        for key, m in cases.items():
            for i, row in enumerate(m, 1):
                for j, value in enumerate(row, 1):
                    f.write(f"{key}\tr{i}\tc{j}\t{value}\n")
    script = folder/"reference.R"
    script.write_text(R_CODE, encoding="utf8")
    lines = run([rscript, "--vanilla", script, data], folder, "R").splitlines()
    require(len(lines) == len(cases)+1, "Incomplete R reference output")
    header = lines[0].split("\t")
    require(len(header) == 4 and header[::2] == ["R", "stats"], "Unrecognized R version line")
    reference = {}
    for label, line in zip(cases, lines[1:], strict=True):
        key, value = line.split("\t")
        require(label == key, "Unexpected R comparison order")
        reference[label] = float(value)
    out = folder/"results"
    run([java, "-jar", jar, "study-stats", "fisher-table", "--input", data, "--out", out,
         "--no-config", "--no-log"], folder, "Java")
    require((out/"fisher.tsv").is_file(), "Missing Java fisher.tsv")
    with (out/"fisher.tsv").open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == HEADER, "Check fisher.tsv column order")
        rows = list(reader)
    require([row["TABLE"] for row in rows] == list(cases), "Java table order or count changed")
    return rows, reference, dict(R=header[1], stats=header[3]), sha(data)


def verify(cases, expected, rows, reference):
    errors = dict.fromkeys(HEADER[4:8], 0.0)
    largest = 0.0
    exceptions = []
    for row in rows:
        key = row["TABLE"]
        m = cases[key]
        require(None not in row and None not in row.values() and row["STATUS"] == "OK",
                f"Expected a complete exact result for {key}")
        require([int(row[k]) for k in HEADER[1:4]] == [len(m), len(m[0]), sum(map(sum, m))],
                f"Dimension or total mismatch for {key}")
        p, seen, _ = expected[key]
        targets = (float(p), log(float(p)), float(seen), log(float(seen)))
        for field, target in zip(HEADER[4:8], targets, strict=True):
            actual = float(row[field])
            delta = abs(actual-target)
            require(isfinite(actual) and delta <= JAVA_TOL,
                    f"{key} {field}: expected {target!r}, got {actual!r}")
            if field in ("P", "OBSERVED_P"):
                require(0 < actual <= 1 and delta <= JAVA_TOL*target,
                        f"{key} {field} outside probability or relative tolerance")
            errors[field] = max(errors[field], delta)
        r = reference[key]
        require(isfinite(r) and 0 < r <= 1+R_TOL, f"Invalid R probability at {key}")
        delta = abs(float(row["P"])-r)
        if key == "near" and abs(r-1) <= R_TOL:
            exceptions.append(dict(table=key, counts=m, rational_p=float(p),
                                   java_p=float(row["P"]), r_p=r, abs_difference=delta,
                                   reason="The adjacent mode is heavier by 1/10004568 in relative terms. "
                                          "R includes it at relative tolerance 1e-7. Integer ordering excludes it."))
        else:
            require(delta <= R_TOL, f"{key} differs from R. Java {row['P']}, R {r!r}")
            largest = max(largest, delta)
    return errors, largest, exceptions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for param in ("java", "jar", "rscript", "report"):
        parser.add_argument("--"+param, required=True, type=Path)
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Choose a new report path")
    java, jar, rscript = (p.resolve(strict=True) for p in (args.java, args.jar, args.rscript))
    if not all(p.is_file() for p in (java, jar, rscript)):
        raise Unavailable("Supply the Java executable, OmicsMatic JAR and Rscript executable.")
    before = sha(jar)
    cases, expected, classes = controls()
    with TemporaryDirectory(prefix="Fisher tables ") as tmp:
        rows, reference, versions, counts_hash = calculate(Path(tmp), cases, java, jar, rscript)
    errors, largest, exceptions = verify(cases, expected, rows, reference)
    require(before == sha(jar), "JAR changed during comparison")
    p, seen, tables = expected["large"]
    report = dict(status="PASS", jar_sha256=before, counts_sha256=counts_hash,
                  versions=versions, tables=len(cases), small_tables=len(cases)-2,
                  integer_oracle_tables=len(expected), max_abs_errors=errors,
                  r_agreements=len(cases)-len(exceptions), max_abs_r_excluding_exceptions=largest,
                  discrepancies=exceptions, java_tolerance=JAVA_TOL, r_tolerance=R_TOL,
                  large=dict(counts=LARGE, feasible_tables=tables, permutation_classes=classes,
                             rational_p=str(p), p=float(p), observed_p=float(seen), r_p=reference["large"]),
                  near=dict(counts=NEAR, feasible_tables=expected["near"][2],
                            exact_p=float(expected["near"][0]), r_p=reference["near"]))
    with args.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")
    print(f"PASS. {len(cases)} rational checks and {report['r_agreements']} R agreements.")
    if exceptions:
        print("WARNING. Inspect discrepancies in the JSON report. R includes the near-tied mode.",
              file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except (Unavailable, FileNotFoundError, PermissionError) as error:
        print(f"SKIP3. {error} Check Java, the JAR, Rscript and directory access.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, subprocess.SubprocessError, csv.Error, ArithmeticError) as error:
        print(f"FAIL2. {error} Check synthetic comparisons and use a fresh report path.", file=sys.stderr)
        sys.exit(2)
