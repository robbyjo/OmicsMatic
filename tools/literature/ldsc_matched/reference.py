# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate synthetic matched SNP controls and run the unchanged CBIIT partitioned Hsq estimator."""
import argparse
import hashlib
import importlib
import json
from pathlib import Path
import sys
import types
import zipfile

import numpy as np
import pandas
import scipy

REVISION = "6c673952cee74bd5c57aef1555a03b1c015399a0"
FIXTURES = Path(__file__).resolve().parents[3] / "src/test/resources/org/jlinalg/xwas/ldsc-stratified"
TRAITS = ["lnc", "circ", "pcg"]
MAF = [0.05, 0.2, 0.35]
DISTANCE = [1000, 10000, 50000]
SEED = 1729


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_original(source):
    with zipfile.ZipFile(FIXTURES / "reference-fixtures.zip") as z:
        guards = json.loads(z.read("provenance.json"))["source_guards"]
    for name, pin in guards.items():
        p = source / name
        if p.stat().st_size != pin["bytes"] or sha(p) != pin["sha256"]:
            raise ValueError("Wrong upstream revision for " + name)
    module = types.ModuleType("ldscore")
    module.__path__ = [str(source / "ldscore")]
    sys.modules["ldscore"] = module
    return importlib.import_module("ldscore.regressions").Hsq


def next_int(seed):
    """Independent replay of java.util.Random's bounded 31-bit draws."""
    mask = (1 << 48) - 1
    state = (seed ^ 0x5DEECE66D) & mask

    def sample(n):
        nonlocal state
        while True:
            state = (state * 0x5DEECE66D + 11) & mask
            v = state >> 17
            if n & (n - 1) == 0:
                return n * v >> 31
            if v - v % n + n - 1 < 2**31:
                return v % n
    return sample


def sample_controls(groups, pool, targets, repeats):
    candidates = {}
    for snp in np.flatnonzero(pool):
        candidates.setdefault(groups[snp], []).append(int(snp))
    sampled = []
    for t, column in enumerate(targets.T):
        rng = next_int(SEED + 0x9E3779B97F4A7C15 * t)
        members = np.flatnonzero(column)
        draws = []
        for _ in range(repeats):
            lists = {key: row.copy() for key, row in candidates.items()}
            draw = []
            for snp in members:
                choices = lists[groups[snp]]
                # Remove the chosen item by moving the first remaining candidate to its slot.
                j = rng(len(choices))
                draw.append(choices[j])
                choices[j] = choices[0]
                del choices[0]
            draws.append(draw)
        sampled.append((members.tolist(), draws))
    return sampled


def write_rows(path, header, rows):
    with path.open("w", encoding="utf8", newline="\n") as f:
        print(*header, sep="\t", file=f)
        for row in rows:
            print(*row, sep="\t", file=f)


def control(root, estimator, mode, repeats, intercept, blocks, baseline):
    root.mkdir()
    rng = np.random.RandomState(20261221 + baseline)
    size = 1440
    ids = ["s" + str(i) for i in range(size)]
    chrom = np.arange(size) // 240 + 1
    bp = np.arange(size) % 240 * 1000 + 101
    maf = rng.randint(1, 51, size=size) / 100
    distance = rng.choice([0, 43, 999, 1000, 5438, 9999, 10000, 41079, 50000, 53049], size)
    counted = maf > .05
    base = (rng.uniform(size=(size, baseline)) < rng.uniform(.18, .63, baseline)).astype(int)
    base[:, 0] = 1
    targets = (rng.uniform(size=(size, len(TRAITS))) < [.045, .065, .081]).astype(int)
    # Include shared target SNPs and additional ineligible background.
    targets[:3, :] = 1
    pool = (targets.sum(axis=1) == 0) & (np.arange(size) % 17 != 0)
    groups = list(zip(np.searchsorted(MAF, maf, side="right"),
                      np.searchsorted(DISTANCE, distance, side="right")))
    sampled = sample_controls(groups, pool, targets, repeats)
    focal = np.flatnonzero(np.arange(size) % 5 != 1)
    n = rng.randint(20000, 80001, size=len(focal)).astype(float)
    w = rng.uniform(.7, 4.0, len(focal))
    # A dense matrix here deliberately differs from the production sparse accumulation.
    kernel = np.zeros((len(focal), size))
    edges = []
    for row, i in enumerate(focal):
        for k in range(max(i-3, 0), min(size, i+4)):
            if chrom[k] != chrom[i]:
                continue
            kernel[row, k] = [1.0, .11, .017, -.0004][abs(i-k)]
            edges.append([ids[i], ids[k], kernel[row, k]])
    observed = np.column_stack((base, targets))
    beta = rng.uniform(-.03, .08, observed.shape[1]) * 1e-5
    beta[0] = 3e-6
    beta[-3:] = [9e-6, 5e-6, 6e-6]
    y = (1.04 if intercept is None else intercept) + n * (kernel @ observed @ beta) + rng.uniform(-.06, .06, len(n))
    header = ["SNP", "CHR", "BP", "MAF", "TSS_DISTANCE", "COUNTED", "POOL"]
    write_rows(root / "reference.tsv", header + ["B"+str(j) for j in range(baseline)] + TRAITS,
               ([ids[i], chrom[i], bp[i], maf[i], distance[i], int(counted[i]), int(pool[i]),
                 *observed[i]] for i in range(size)))
    write_rows(root / "statistics.tsv", ["SNP", "N", "CHISQ", "WEIGHT_LD"],
               ([ids[i], n[u], y[u], w[u]] for u, i in enumerate(focal)))
    write_rows(root / "ld.tsv", ["SNP", "PARTNER", "R2_ADJ"], edges)
    inputs = {p.name: sha(p) for p in root.glob("*.tsv")}
    output = {t: [] for t in TRAITS}
    fitted = 0

    def estimate(matrix, active):
        nonlocal fitted
        columns = matrix[counted]
        m = columns.sum(axis=0)[None, :].astype(float)
        fit = estimator(y[:, None], kernel @ matrix, w[:, None], n[:, None], m,
                        n_blocks=blocks, intercept=intercept, old_weights=True)
        fitted += 1
        coef = np.asarray(fit.coef).ravel()
        delete = np.asarray(fit.jknife.delete_values)[:, :len(coef)] / np.mean(n)
        per_variant = columns @ coef
        leave = columns @ delete.T
        for t in active:
            index = baseline + t
            members = columns[:, index] == 1
            h = per_variant[members].sum()
            fraction = members.mean()
            share = h / fit.tot
            output[TRAITS[t]].append({
                "count": int(members.sum()), "per_snp": float(per_variant[members].mean()),
                "category_h2": float(h), "total_h2": float(fit.tot), "snp_fraction": float(fraction),
                "h2_fraction": float(share), "enrichment": float(share / fraction),
                "tau": float(coef[index]), "intercept": float(fit.intercept),
                "delete": leave[members].mean(axis=0).tolist(),
            })

    all_targets = list(range(3))
    estimate(observed, all_targets)
    for r in range(repeats):
        for active in ([all_targets] if mode == "simultaneous" else [[t] for t in all_targets]):
            matrix = observed.copy()
            for t in active:
                matrix[:, baseline + t] = 0
                matrix[sampled[t][1][r], baseline + t] = 1
            estimate(matrix, active)
    ratios = {}
    for trait, series in output.items():
        x = series[0]["per_snp"]
        controls = np.array([row["per_snp"] for row in series[1:]])
        ybar = np.mean(controls)
        d = np.array([row["delete"] for row in series])
        covariance = np.cov(np.stack([d[0], d[1:].mean(axis=0)]), bias=True) * (blocks - 1)
        grad = np.array([1 / ybar, -x / (ybar * ybar)])
        se = np.sqrt(grad @ covariance @ grad)
        sx, sy = np.sqrt(np.diag(covariance))
        critical = scipy.stats.norm.ppf(.975)
        ratios[trait] = dict(observed_per_snp=x, control_mean=ybar, fold=x / ybar, delta_se=se,
                             lower95=x / ybar - critical * se, upper95=x / ybar + critical * se,
                             observed_se=sx, control_se=sy, covariance=covariance[0, 1],
                             control_mc_se=controls.std(ddof=1) / repeats**.5,
                             weak_denominator=bool(abs(ybar) <= critical * sy))
    protocol = {"targets": ",".join(TRAITS), "maf-cuts": ",".join(map(str, MAF)),
                "distance-cuts": ",".join(map(str, DISTANCE)), "seed": str(SEED),
                "controls": mode, "repeats": str(repeats), "blocks": str(blocks),
                "intercept": "free" if intercept is None else str(intercept)}
    record = dict(options=protocol, inputs=inputs, rows=len(focal), models=fitted, sampled=sampled,
                  results=ratios, fits=output, separators=np.linspace(0, len(focal), blocks+1).astype(int).tolist())
    (root / "expected.json").write_text(json.dumps(record, allow_nan=False) + "\n", encoding="utf8")
    return dict(models=fitted, inputs=inputs, expected=sha(root / "expected.json"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="CBIIT/ldsc checkout " + REVISION)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    estimator = load_original(args.source.resolve())
    args.out.mkdir()
    cases = {"joint": control(args.out / "joint", estimator, "simultaneous", 100, None, 16, 53),
             "single": control(args.out / "single", estimator, "one-at-time", 100, 1., 12, 5)}
    summary = dict(cases=cases, revision=REVISION, reference_sha256=sha(Path(__file__)),
                   numpy=np.__version__, pandas=pandas.__version__, scipy=scipy.__version__)
    (args.out / "reference.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
