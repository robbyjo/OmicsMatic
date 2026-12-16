"""Compare R008 presets on synthetic PCs with direct PhenoGraph 1.5.7 calls."""

import argparse
import csv
import hashlib
from importlib.metadata import version
import json
import multiprocessing as mp
import os
from pathlib import Path
import subprocess
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
# Only affects worker count in PhenoGraph's final label size sort.
mp.cpu_count = lambda: 1

import numpy as np
import phenograph
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

SEED = 24
SETTINGS = {"sweep": list(range(10, 101, 5)), "broad": [15], "cd4": [60]}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixtures():
    rng = np.random.default_rng(2047)
    # Four distant families, each containing two separated subpopulations.
    sub = np.repeat(np.arange(8), [47, 54, 49, 55, 51, 56, 53, 57])
    data = rng.normal(size=(len(sub), 18))
    data[:, 0] += 120 * (sub // 2)
    data[:, 1] += 24 * (sub % 2)
    rng.shuffle(data)
    # Separate CD4-like matrix with five coordinates and a small group.
    cd4 = rng.normal(size=(179, 5))
    cd4[:, 0] += 18 * np.repeat(np.arange(3), [75, 89, 15])
    return {"pcs": data, "cd4": cd4}


def ids(n):
    return ["NA", "007", "café"] + ["cell-" + str(i) for i in range(3, n)]


def graph_hash(g):
    g = g.tocsr()
    g.sort_indices()
    return hashlib.sha256(g.indptr.astype("<i8").tobytes() + g.indices.astype("<i8").tobytes()
                          + g.data.astype("<f8").tobytes()).hexdigest()


def reference(folder):
    folder.mkdir()
    os.chdir(folder)
    matrices = fixtures()
    for name, x in matrices.items():
        with open(name + ".tsv", "w", newline="", encoding="utf8") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["cell", *["PC%d" % (i+1) for i in range(x.shape[1])]])
            w.writerows([[c, *v] for c, v in zip(ids(len(x)), x)])
    result = {}
    for mode in ("broad", "cd4", "sweep"):
        x = matrices["cd4" if mode == "cd4" else "pcs"]
        result[mode] = []
        for k in SETTINGS[mode]:
            if mode == "sweep":
                calls, graph, q = phenograph.cluster(x, k=k, n_jobs=1)
            else:
                calls, graph, q = phenograph.cluster(
                    x, k=k, n_jobs=1, clustering_algo="leiden",
                    resolution_parameter=0.2 if mode == "broad" else 0.08, seed=SEED)
            c, _ = sparse.csgraph.connected_components(graph, directed=False)
            print(mode, k, c, np.unique(calls, return_counts=True), q, flush=True)
            result[mode].append({"k": k, "graph": graph_hash(graph), "components": int(c),
                                 "edges": int(graph.nnz), "q": float(q), "labels": calls.tolist()})
    Path("reference.json").write_text(json.dumps(result), encoding="utf8")


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(folder, mode, expected):
    runs = read(folder / "runs.tsv")
    calls = read(folder / "assignments.tsv")
    labels = []
    agreements = []
    deltas = []
    assert [int(r["k"]) for r in runs] == SETTINGS[mode] == [r["k"] for r in expected]
    assert [c["cell"] for c in calls] == ids(len(expected[0]["labels"]))
    assert list(calls[0]) == ["cell", *["k%d" % k for k in SETTINGS[mode]]]
    assert read(folder / "runtime.tsv")[0]["version_or_hash"] == "1.5.7"
    for row, target in zip(runs, expected):
        k = target["k"]
        assert row["backend"] == ("louvain" if mode == "sweep" else "leiden")
        assert row["resolution"] == {"broad": "0.2", "cd4": "0.08", "sweep": "."}[mode]
        graph = sparse.load_npz(folder / ("graph-%d.npz" % k))
        assert graph_hash(graph) == target["graph"], (mode, k, "weights")
        assert int(row["components"]) == target["components"]
        assert int(row["edges"]) == target["edges"]
        values = [int(c["k%d" % k]) for c in calls]
        assert int(row["outliers"]) == values.count(-1)
        assert int(row["clusters"]) == len(set(values) - {-1})
        labels.append(values)
        agreements.append(float(adjusted_rand_score(target["labels"], values)))
        deltas.append(abs(float(row["q"]) - target["q"]))
        if mode != "sweep":
            assert values == target["labels"] and deltas[-1] < 1e-12
    report = dict(cells=len(calls), graphs=len(runs), graph_entries=sum(t["edges"] for t in expected),
                  compared_assignments=len(runs)*len(calls), min_reference_ari=min(agreements),
                  max_reference_q_difference=max(deltas))
    if mode == "sweep":
        matrix = read(folder / "adjusted-rand.tsv")
        assert [r["setting"] for r in matrix] == ["k%d" % k for k in SETTINGS["sweep"]]
        errors = []
        for row, a in zip(matrix, labels):
            for k, b in zip(SETTINGS["sweep"], labels):
                errors.append(abs(float(row["k%d" % k]) - adjusted_rand_score(a, b)))
        assert max(errors) < 1e-12
        assert any(0.1 < float(row["k100"]) < 0.95 for row in matrix)
        report.update(ari_comparisons=len(errors), max_sklearn_ari_error=max(errors),
                      stochastic_runs=[dict(k=k, ari=a, abs_q_difference=d) for k, a, d in
                                       zip(SETTINGS["sweep"], agreements, deltas) if a < 1 or d > 1e-12])
        # Louvain uses random restarts. Record any drift even inside the tolerance.
        assert min(agreements) > 0.90 and max(deltas) < 0.01, report
    return report


def verify(command, work, ref, reuse=False):
    expected = json.loads((ref / "reference.json").read_text(encoding="utf8"))
    for name, x in fixtures().items():
        rows = read(ref / (name + ".tsv"))
        assert [r["cell"] for r in rows] == ids(len(x))
        assert np.array_equal(x, [[float(r["PC%d" % (i+1)]) for i in range(x.shape[1])] for r in rows])

    def run(name, args, code=0):
        dest = work / name
        result = subprocess.run([*command, "phenograph", *args, "--out", dest],
                                capture_output=True, cwd=work, timeout=1100)
        assert result.returncode == code, (name, result.returncode, result.stderr[-1200:])
        assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code
        if code:
            assert not (dest / "assignments.tsv").exists()
            assert (b"SKIP3" if code == 3 else b"FAIL2") in result.stderr
        return dest

    report = {}
    for mode in ("broad", "cd4", "sweep"):
        table = ref / ("cd4.tsv" if mode == "cd4" else "pcs.tsv")
        args = ["cluster", "--pcs", table, "--python", sys.executable,
                "--preset", mode, "--graphs", "yes"]
        if mode != "sweep":
            args.extend(["--seed", str(SEED)])
        folder = work / mode if reuse else run(mode, args)
        report[mode] = check(folder, mode, expected[mode])
    cmp = run("compare", ["compare", "--assignments", work / "sweep/assignments.tsv"])
    assert sha(cmp / "adjusted-rand.tsv") == sha(work / "sweep/adjusted-rand.tsv")
    run("missing", ["cluster", "--pcs", ref / "pcs.tsv", "--preset", "broad", "--python", work / "absent"], 3)
    run("invalid", ["cluster", "--pcs", ref / "pcs.tsv", "--preset", "sweep",
                    "--python", sys.executable, "--seed", "43"], 2)
    report.update(missing_runtime=3, invalid_options=2, reference_sha256=sha(ref / "reference.json"),
                  verifier_sha256=sha(Path(__file__)), python=sys.version.split()[0],
                  versions={p: version(p) for p in ("PhenoGraph", "scipy", "numpy", "igraph",
                                                      "leidenalg", "scikit-learn")})
    return report


def main():
    if not __debug__:
        raise RuntimeError("This verifier requires Python assertions")
    if version("PhenoGraph") != "1.5.7":
        raise RuntimeError("Use PhenoGraph 1.5.7")
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--make-reference", action="store_true")
    for name in ("java", "jar", "work", "receipt"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    if args.make_reference:
        reference(args.reference.resolve())
        return
    if not all((args.jar, args.java, args.work, args.receipt)):
        parser.error("Supply --java --jar --work --receipt for JAR validation")
    args.work.mkdir()
    report = verify([args.java.resolve(), "-jar", args.jar.resolve()],
                    args.work.resolve(), args.reference.resolve())
    report["jar_sha256"] = sha(args.jar)
    args.receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
