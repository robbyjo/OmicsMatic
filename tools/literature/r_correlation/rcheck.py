# SPDX-License-Identifier: GPL-3.0-or-later
"""Differential checks against installed R stats::cor.test, without Python dependencies."""

import csv
import io
import math
import random
import subprocess
from pathlib import Path


REFERENCE = r"""
a <- commandArgs(trailingOnly=TRUE)
stopifnot(as.character(getRversion()) == "4.6.1")
data <- read.delim(a[1], na.strings="NA", colClasses=c("character","numeric","numeric"))
fmt <- function(x) if (is.na(x)) "NA" else sprintf("%.17g", x)
cat("group\tn\testimate\tstatistic\tp\tlower\tupper\twarnings\n")
for (g in unique(data$g)) {
    d <- data[data$g == g, ]
    args <- list(x=d$x, y=d$y, method=a[2], alternative=a[3])
    if (a[2] == "pearson") args$conf.level <- 0.90
    if (a[4] != "auto") args$exact <- a[4] == "true"
    warnings <- 0L
    fit <- withCallingHandlers(do.call(stats::cor.test, args), warning=function(w) {
        warnings <<- warnings + 1L
        invokeRestart("muffleWarning")
    })
    ci <- if (is.null(fit$conf.int)) c(NA_real_, NA_real_) else fit$conf.int
    results <- c(fit$estimate, fit$statistic, fit$p.value, ci)
    cat(paste(c(g, sum(complete.cases(d)), vapply(results, fmt, ""), warnings),
              collapse="\t"), "\n", sep="")
}
"""


def fixtures():
    groups = {
        "three": [(1, 3), (2, 1), (4, 2)],
        "ties": [(1, 3), (1, 5), (2, 5), (4, 2), (5, 8), (6, 9), (7, 6)],
        "missing": [(1, "NA"), (3, 8), (4, 7), ("NA", 5), (5, 2),
                    (6, 4), ("NA", "NA"), (7, 6), (8, 1)],
        "constant": [(9, j) for j in range(7)],
        "perfect": [(j, j) for j in range(8)],
        "inverse": [(j, -j) for j in range(8)],
        "ordinary": [(-5, 6), (-3, -3), (-2, -7), (0, 1), (3, -1), (7, -2),
                     (9, -4), (15, 11), (20, -17), (21, -6), (22, -13), (30, -8)],
    }
    rng = random.Random(4129)
    for n in (9, 10, 1290, 1291):
        groups[f"n{n}"] = list(enumerate(rng.sample(range(n), n)))
    return groups


def run(command, script=None):
    proc = subprocess.run(command, text=True, input=script, capture_output=True,
                          encoding="utf-8", errors="replace")
    if proc.returncode:
        raise ValueError(f"{command} exited {proc.returncode}\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout


def table(stream, expected):
    rows = list(csv.DictReader(stream, delimiter="\t"))
    data = {r["group"]: r for r in rows}
    if len(rows) != len(data) or set(data) != set(expected):
        raise ValueError(f"Missing, extra or duplicate groups: {list(data)} vs {list(expected)}")
    return data


def compare(java: Path, jar: Path, rscript: Path, out: Path):
    out.mkdir()
    groups = fixtures()
    fields = ("estimate", "statistic", "p", "lower", "upper")
    maxima = dict.fromkeys(fields, 0.0)
    checks = rows = skipped_t = tied_fallbacks = 0
    alternatives = ("two.sided", "less", "greater")
    for method in ("pearson", "spearman"):
        if method == "spearman":
            groups["two"] = [(0, 7), (2, 4)]
        source = out / (method + ".tsv")
        with source.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("g", "x", "y"))
            for group, pairs in groups.items():
                writer.writerows((group, x, y) for x, y in pairs)
        for alternative, mode in zip(alternatives, ("auto", "true", "false")):
            exact = mode if method == "spearman" else "auto"
            tag = f"{method}-{alternative}-{exact}"
            dest = out / tag
            controls = ["--exact", exact] if method == "spearman" else ["--confidence", "0.90"]
            reference = run([rscript, "--vanilla", "-", source, method, alternative, exact], REFERENCE)
            expected = table(io.StringIO(reference), groups)
            if method == "spearman" and exact != "false":
                if int(expected["ties"]["warnings"]) == 0:
                    raise ValueError(f"{tag} R did not issue the expected ties warning")
                tied_fallbacks += 1
            run([java, "-jar", jar, "r-stats", "cor", "--input", source,
                 "--x", "x", "--y", "y", "--group", "g", "--method", method,
                 "--alternative", alternative, *controls, "--out", dest])
            with (dest / "correlations.tsv").open(encoding="utf-8", newline="") as stream:
                actual = table(stream, groups)
            for group, ref in expected.items():
                got = actual[group]
                rows += 1
                if got["n"] != ref["n"]:
                    raise ValueError(f"{tag}/{group} n={got['n']}, R={ref['n']}")
                for key in fields:
                    if method == "pearson" and key == "statistic" and group in ("perfect", "inverse"):
                        if not float(got[key]) * float(ref["estimate"]) > 1e6:
                            raise ValueError(f"{tag}/{group} expected extreme signed t, got {got[key]}")
                        skipped_t += 1
                        continue
                    a, b = got[key], ref[key]
                    checks += 1
                    if a == b and a in ("NA", "Inf", "-Inf"):
                        continue
                    if a in ("NA", "Inf", "-Inf") or b in ("NA", "Inf", "-Inf") or not math.isclose(
                            float(a), float(b), abs_tol=3e-12, rel_tol=2e-10):
                        raise ValueError(f"{tag}/{group} {key}={a}, R={b}")
                    maxima[key] = max(maxima[key], abs(float(a) - float(b)))
    return {"R": "4.6.1", "calls": 6, "rows": rows, "checked_fields": checks,
            "extreme_t_sign_checks": skipped_t, "R_tied_fallbacks": tied_fallbacks,
            "max_abs_error": maxima}
