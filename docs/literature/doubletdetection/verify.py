"""Exercise DoubletDetection's live PhenoGraph classifier and audit its stochastic partitions."""
import argparse
from collections import Counter
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["java", "jar", "work", "receipt"]:
        parser.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=True)
    parser.add_argument("--iterations", type=int, default=3)
    args = parser.parse_args()
    if not __debug__ or args.receipt.exists():
        raise ValueError("Use a fresh receipt and Python without optimization")
    w = args.work
    w.mkdir(parents=True)
    os.environ.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                      MPLCONFIGDIR=str(w/"mpl"), NUMBA_CACHE_DIR=str(w/"numba"))
    import numpy as np
    from scipy.stats import hypergeom
    import doubletdetection as dd

    def run(code, name, *argv):
        dest = w/name
        proc = subprocess.run([args.java, "-jar", args.jar, "doubletdetection", *argv,
                               "--out", dest, "--no-log", "--no-config"], cwd=w,
                              capture_output=True, text=True, timeout=1800)
        assert proc.returncode == code, (name, proc.stdout, proc.stderr)
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code
        if code:
            assert ("SKIP3" if code == 3 else "FAIL2") in proc.stderr
            assert not (dest/"calls.tsv").exists() and (dest/"WARNINGS.md").exists()
        return dest

    # One artificial library with two populations and 40 sums. No study records are used.
    rng = np.random.default_rng(201)
    x = rng.poisson(0.2, (400, 75))
    for i in range(2):
        x[180*i:180*(i+1), 30*i:30*(i+1)] += rng.poisson(5, (180, 30))
    x[360:] = x[:40] + x[180:220]
    names = [f"cell-{i}" for i in range(len(x))]
    counts = w/"counts.tsv"
    with counts.open("w", encoding="utf8", newline="") as f:
        print("cell", "gene", "count", sep="\t", file=f)
        for i, j in zip(*np.nonzero(x)):
            print(names[i], f"g-{j}", int(x[i, j]), sep="\t", file=f)

    run(3, "missing", "fit", "--counts", counts, "--python", w/"absent")
    run(2, "invalid", "fit", "--counts", counts, "--python", sys.executable, "--iterations", "1")
    iters = args.iterations
    fit = run(0, "fit", "fit", "--counts", counts, "--python", sys.executable, "--iterations", str(iters))
    assert "Louvain" in (fit/"WARNINGS.md").read_text()
    partitions = table(fit/"partitions.tsv")
    assert [r["cell"] for r in partitions if r["kind"] == "observed"] == names
    assert len(partitions) == 500 and all(r["kind"] == "synthetic" for r in partitions[400:])
    logs = np.empty((iters, len(x)))
    for i in range(iters):
        z = [int(r[f"iter{i+1}"]) for r in partitions]
        orig = Counter(z[:400])
        fake = Counter(z[400:])
        # The upstream tail is strict. Outliers count in the population and are masked in voting.
        lp = {k: hypergeom.logsf(fake[k], 500, 100, fake[k]+orig[k]) if k >= 0 else np.nan for k in orig}
        logs[i] = [lp[k] for k in z[:400]]
    observed = table(fit/"logp.tsv")
    assert [r["cell"] for r in observed] == names
    got = np.array([[float(r[f"iter{i+1}"]) for r in observed] for i in range(iters)])
    np.testing.assert_allclose(got, logs, rtol=1e-9, atol=1e-9, equal_nan=True)

    # Run the real 4.2 decision methods on independent SciPy tails for the very same partitions.
    model = dd.BoostClassifier(n_iters=iters, clustering_algorithm="phenograph", standard_scaling=True)
    model.all_log_p_values_ = logs
    for p, voter, source in [(1e-16, 0.3, fit), (0.01, 0.75, None)]:
        score = run(0, "score-" + str(voter), "score", "--partitions", fit/"partitions.tsv",
                    "--p", str(p), "--voter", str(voter))
        if source:
            for filename in ["calls.tsv", "retained.tsv", "logp.tsv"]:
                assert sha(source/filename) == sha(score/filename)
        labels = model.predict(p_thresh=p, voter_thresh=voter)
        values = np.ma.filled(model.doublet_score(), np.nan)
        calls = table(score/"calls.tsv")
        assert [r["cell"] for r in calls] == names
        assert [r["cell"] for r in table(score/"retained.tsv")] == [s for s, c in zip(names, labels) if c == 0]
        assert 1 in labels and 0 in labels
        for key, comparison in [("label", labels), ("doublet_score", values),
                                ("voting_average", model.voting_average_),
                                ("valid", np.isfinite(logs).sum(axis=0)),
                                ("votes", (np.isfinite(logs) & (logs <= np.log(p))).sum(axis=0))]:
            column = [np.nan if row[key] == "NA" else float(row[key]) for row in calls]
            np.testing.assert_allclose(column, comparison, rtol=1e-9, atol=1e-9, equal_nan=True)
        print("calls", p, voter, int((labels == 1).sum()), "masked", int(np.isnan(labels).sum()))
    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  versions={r["provider"]: r["version"] for r in table(fit/"versions.tsv")},
                  synthetic_counts_sha256=sha(counts), synthetic_cells=len(names), genes=x.shape[1],
                  iterations=iters, probabilities_checked=logs.size, score_profiles=2,
                  all_labels_and_retained_matched=True, rtol=1e-9, atol=1e-9,
                  comparator="Same stochastic partitions. SciPy logsf and DoubletDetection 4.2 decision methods.",
                  missing_exit=3, invalid_exit=2)
    assert report["versions"]["doubletdetection"] == version("doubletdetection") == "4.2"
    with args.receipt.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print("PASS", args.receipt)


if __name__ == "__main__":
    main()
