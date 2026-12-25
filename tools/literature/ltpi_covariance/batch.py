# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate one synthetic shared-sample panel and fit both packaged LDSC batches."""

import csv
import itertools
import math
import random
import subprocess
from pathlib import Path


TRAITS = ("A", "B", "C")
SNPS, N, M = 6000, 80000, 500000
H2 = (0.30, 0.24, 0.36)
GENETIC = (0.55, 0.45, -0.50)
RESIDUAL = (0.50, 0.55, -0.45)


def _write(path, header, data):
    with path.open("x", encoding="utf-8", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


def _rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _panel(directory):
    rng = random.Random(147)
    reference = []
    traits = {t: [] for t in TRAITS}

    def factor(loadings, variance):
        shared = rng.gauss(0, 1)
        return [math.sqrt(v) * (a * shared + math.sqrt(1 - a*a) * rng.gauss(0, 1))
                for a, v in zip(loadings, variance)]

    for i in range(SNPS):
        snp = f"rs{i + 1}"
        ld = rng.uniform(1, 38)
        reference.append((1 + i // 1000, snp, (1 + i % 1000) * 1000, ld, rng.uniform(1, 15)))
        # Shared participants and standardized traits. The conditional Z covariance
        # is G + E + (N * L2 / M) G. All draws enter both fits without screening.
        baseline = factor(GENETIC, H2)
        noise = factor(RESIDUAL, [1 - h for h in H2])
        signal = factor(GENETIC, H2)
        for j, t in enumerate(TRAITS):
            z = baseline[j] + noise[j] + math.sqrt(N * ld / M) * signal[j]
            traits[t].append((snp, "A", "C", z, N))

    _write(directory / "reference.tsv", "CHR SNP BP L2 W_L2", reference)
    _write(directory / "traits.tsv", "trait file", [(t, t + ".tsv") for t in TRAITS])
    for t in TRAITS:
        _write(directory / (t + ".tsv"), "SNP A1 A2 Z N", traits[t])


def _verify(directory):
    h2, rg = directory / "h2", directory / "rg"
    for file in ("traits.tsv", "estimates.tsv"):
        rows = _rows(h2 / file)
        if [r["trait"] for r in rows] != list(TRAITS):
            raise ValueError(f"Unexpected traits in {file}")
        for r in rows:
            if file == "traits.tsv":
                if r["status"] != "OK" or int(r["retained"]) != SNPS:
                    raise ValueError(f"Incomplete heritability fit for {r['trait']}")
            elif not (r["scale"] == "observed" and 0 < float(r["h2"]) < 1
                      and 0 < float(r["intercept"]) < math.inf and 0 < float(r["intercept_se"]) < math.inf):
                raise ValueError(f"Invalid free-intercept fit for {r['trait']}")

    expected = list(itertools.combinations(TRAITS, 2))
    pairs = _rows(rg / "pairs.tsv")
    diagnostics = _rows(rg / "diagnostics.tsv")
    correlations = _rows(rg / "correlations.tsv")
    for data in (pairs, diagnostics, correlations):
        if [(r["trait1"], r["trait2"]) for r in data] != expected:
            raise ValueError("Expected all three ordered trait pairs")
    for p, d, c in zip(pairs, diagnostics, correlations):
        if not (p["pair"] == d["pair"] == c["pair"] and p["status"] == d["status"] == "OK"
                and int(p["n_snps"]) == int(c["n_snps"]) == SNPS
                and all(p[k] == "free" for k in ("h2_intercept1", "h2_intercept2", "gcov_intercept"))
                and 0 < float(d["h2_1"]) < 1 and 0 < float(d["h2_2"]) < 1
                and 0 < abs(float(d["gcov_intercept"])) < 1
                and 0 < float(d["gcov_intercept_se"]) < math.inf
                and 0 < abs(float(c["rg"])) < 1 and float(c["rg"]) == float(d["raw_rg"])):
            raise ValueError(f"Invalid paired fit for {p['trait1']} and {p['trait2']}")


def generate(java: Path, jar: Path, directory: Path):
    """Fit all three traits and all three pairs in a new directory."""
    directory = directory.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    _panel(directory)
    common = ["--traits", directory / "traits.tsv", "--reference", directory / "reference.tsv",
              "--m", str(M), "--n-blocks", "30"]
    for mode, args in [("h2", ["--intercept-h2", "free", "--two-step", "off"]),
                       ("rg", ["--pairs", "all", "--model", "free"])]:
        subprocess.run([java.resolve(), "-jar", jar.resolve(), "ldsc-tools", mode + "-batch",
                        *common, *args, "--out", directory / mode], cwd=directory, check=True)
    _verify(directory)
