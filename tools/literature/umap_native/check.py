#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the native UMAP CLI with umap-learn 0.5.3 on synthetic numbers.

Run with --java PATH --jar PATH --report NEW.json. The report is created only
after all checks pass. The synthetic inputs and every CLI run are temporary.
"""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

for name in ("NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy import sparse
from sklearn.metrics import pairwise_distances
from umap.umap_ import find_ab_params, fuzzy_simplicial_set, simplicial_set_embedding


SEED = 42
K = 8
N = 64
LABELS = np.arange(N) % 4
IDS = [f"point_{(17*i) % N:03d}" for i in range(N)]  # Deliberately nonlexical order.
INDEX = {s: i for i, s in enumerate(IDS)}
EDGE_HEADER = ["source", "target", "weight"]
LIMITS = {
    "max_abs_sigma": 3e-5,
    "max_abs_rho": 2e-6,
    "max_abs_weight_euclidean": 3e-5,
    "max_abs_weight_cosine": 2e-4,
    "max_abs_weight_supplied": 1e-7,
    "max_abs_coordinate_2_epochs": 5e-4,
    "min_group_purity_at_7": 0.90,
    "min_input_recall_at_7": 0.40,
    "max_input_recall_loss_vs_reference": 0.15,
}


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def write_table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as out:
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(header)
        table.writerows(rows)


def read_table(path, header):
    with path.open(encoding="utf-8", newline="") as stream:
        table = csv.reader(stream, delimiter="\t", strict=True)
        require(next(table, None) == header, f"{path}: expected header {header}")
        rows = list(table)
    require(all(len(r) == len(header) for r in rows), f"{path}: ragged rows")
    return rows


def coordinates_header(dims):
    return ["obs_id"] + [f"UMAP{j+1}" for j in range(dims)]


def write_points(path, header, x):
    write_table(path, header, ([name, *map(float, row)] for name, row in zip(IDS, x)))


def read_points(path, header):
    rows = read_table(path, header)
    require([row[0] for row in rows] == IDS, f"{path}: missing, reordered or changed obs_id")
    x = np.asarray([row[1:] for row in rows], dtype=np.float64)
    require(np.isfinite(x).all(), f"{path}: nonfinite value")
    return x


def check_edges(path, graph, limit):
    expected = sparse.triu(graph, k=1, format="coo")
    edges = {(int(i), int(j)): float(w) for i, j, w in zip(expected.row, expected.col, expected.data)}
    worst = 0.0
    for source, target, raw in read_table(path, EDGE_HEADER):
        require(source in INDEX and target in INDEX, f"{path}: unknown endpoint")
        key = tuple(sorted((INDEX[source], INDEX[target])))
        require(key in edges, f"{path}: unexpected, duplicate or self edge {key}")
        weight = float(raw)
        require(0 < weight <= 1, f"{path}: invalid weight {raw}")
        worst = max(worst, abs(weight - edges.pop(key)))
    require(not edges, f"{path}: {len(edges)} expected edges missing")
    require(worst <= limit, f"{path}: maximum absolute weight error {worst} > {limit}")
    return {"undirected_edges": int(expected.nnz), "max_abs_weight": worst}


def matrix_reference(x, metric):
    # Give the original implementation the exact search result including self.
    # This avoids conflating approximate neighbour search with fuzzy membership.
    distances = pairwise_distances(x, metric=metric).astype(np.float32)
    np.fill_diagonal(distances, 0)
    order = np.argsort(distances, axis=1, kind="stable")
    indices = np.ascontiguousarray(order[:, :K], dtype=np.int32)
    require(np.array_equal(indices[:, 0], np.arange(N)), "self must be first")
    ordered = np.take_along_axis(distances, order, axis=1)
    require(np.all(ordered[:, K] > ordered[:, K-1]), "tie at neighbour cutoff")
    graph, sigma, rho = fuzzy_simplicial_set(
        x, K, np.random.RandomState(SEED), metric, {},
        knn_indices=indices, knn_dists=np.ascontiguousarray(ordered[:, :K]),
    )[:3]
    return graph.tocsr(), sigma, rho, indices[:, 1:]


def ring_fixture():
    # Four interleaved 16-node rings. Only four unit-weight pairs fire in
    # epoch 1. Low-weight links exercise retention in the exported full graph.
    weights = np.zeros((N, N), dtype=np.float32)
    for group in range(4):
        ring = np.flatnonzero(LABELS == group)
        for hop, weight in enumerate((0.875, 0.55, 0.25, 0.125), 1):
            # Alternate the fourth-hop weight to break the top-seven tie.
            if hop == 4:
                weight = np.where(np.arange(len(ring)) % 8 < 4, 0.14, 0.11)
            weights[ring, np.roll(ring, -hop)] = weight
        weights[ring[0], ring[1]] = 1
        weights[group, (group+1) % 4] = (0.02, 0.003, 0.001, 0.01)[group]
    weights += weights.T
    target = np.argsort(-weights, axis=1, kind="stable")[:, :K-1]
    return sparse.csr_matrix(weights), target


def reference_layout(x, graph, init, dims, epochs, metric="euclidean"):
    ordered = graph.copy().tocsr()
    ordered.sort_indices()
    a, b = find_ab_params(1.0, 0.1)
    result, _ = simplicial_set_embedding(
        data=x, graph=ordered, n_components=dims, initial_alpha=1.0, a=a, b=b,
        gamma=1.0, negative_sample_rate=5, n_epochs=epochs,
        init=init if isinstance(init, str) else init.copy(),
        random_state=np.random.RandomState(SEED), metric=metric,
        metric_kwds={}, densmap=False, densmap_kwds={}, output_dens=False,
        parallel=False, verbose=False,
    )
    require(result.shape == (N, dims) and np.isfinite(result).all(), "invalid reference layout")
    return result


def neighbors(x):
    distances = pairwise_distances(x.astype(np.float64))
    np.fill_diagonal(distances, np.inf)
    return np.argsort(distances, axis=1, kind="stable")[:, :K-1]


def recall(target, observed):
    return float(np.mean(np.any(target[:, :, None] == observed[:, None, :], axis=2)))


def check_layout(name, actual, expected, epochs, target):
    delta = actual - expected
    result = {"coordinate_rmse": float(np.sqrt(np.mean(delta**2))),
              "max_abs_coordinate": float(np.max(np.abs(delta)))}
    if epochs == 2:
        require(result["max_abs_coordinate"] <= LIMITS["max_abs_coordinate_2_epochs"],
                f"{name}: 2-epoch coordinate discrepancy {result}")
        return result

    # Stochastic optimization can amplify tiny floating-point differences.
    # Compare local structure after 200 epochs, report raw drift separately.
    native, upstream = neighbors(actual), neighbors(expected)
    result["native_vs_reference_overlap_at_7"] = recall(native, upstream)
    for label, near in (("native", native), ("reference", upstream)):
        purity = float(np.mean(LABELS[near] == LABELS[:, None]))
        hits = recall(target, near)
        result[label] = {"group_purity_at_7": purity, "input_recall_at_7": hits}
        require(purity >= LIMITS["min_group_purity_at_7"], f"{name}: poor {label} purity {purity}")
        require(hits >= LIMITS["min_input_recall_at_7"], f"{name}: poor {label} recall {hits}")
    loss = result["reference"]["input_recall_at_7"] - result["native"]["input_recall_at_7"]
    require(loss <= LIMITS["max_input_recall_loss_vs_reference"], f"{name}: recall loss {loss}")
    return result


def run_cli(command, folder, name, inputs, dims, epochs, init):
    outputs = ["results.tsv", "graph.tsv"]
    if "--matrix" in inputs:
        outputs.append("bandwidths.tsv")
    for suffix in ("", "-repeat"):
        out = folder / (name + suffix)
        args = [*command, *inputs, *init, "--components", str(dims), "--epochs", str(epochs),
                "--seed", str(SEED), "--out", str(out), "--no-config", "--no-log"]
        process = subprocess.run(args, cwd=folder, stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, timeout=180)
        if process.returncode:
            raise RuntimeError(f"{name} CLI failed ({process.returncode})\n"
                               + process.stdout.decode("utf-8", errors="replace"))
        if "--matrix" not in inputs:
            require(not (out / "bandwidths.tsv").exists(), f"{name}: unexpected bandwidths")
        if suffix:
            for leaf in outputs:
                require((folder / name / leaf).read_bytes() == (out / leaf).read_bytes(),
                        f"{name}: repeat changed {leaf}")
    return folder / name


def check(command, folder):
    write_table(folder / "nodes.tsv", ["obs_id"], ([name] for name in IDS))
    # Numeric features only. Four groups with interleaved IDs and distinct points.
    random = np.random.RandomState(317)
    x = (3.5 * np.eye(4, 6)[LABELS] + random.normal(0, 0.42, (N, 6))).astype(np.float32)
    matrix = folder / "x.tsv"
    write_points(matrix, ["obs_id"] + [f"x{i}" for i in range(6)], x)
    cases = {}
    for metric, dims in (("euclidean", 2), ("cosine", 3)):
        graph, sigma, rho, target = matrix_reference(x, metric)
        reference = reference_layout(x, graph, "random", dims, 200, metric)
        inputs = ["--matrix", str(matrix), "--neighbors", str(K), "--metric", metric]
        init = ["--init", "random"]
        out = run_cli(command, folder, metric, inputs, dims, 200, init)
        header = coordinates_header(dims)
        actual = read_points(out / "results.tsv", header)
        values = read_points(out / "bandwidths.tsv", ["obs_id", "sigma", "rho"])
        stats = check_edges(out / "graph.tsv", graph, LIMITS[f"max_abs_weight_{metric}"])
        for column, (key, original) in enumerate((("max_abs_sigma", sigma), ("max_abs_rho", rho))):
            error = float(np.max(np.abs(values[:, column] - original)))
            require(error <= LIMITS[key], f"{metric}: {key} {error} > {LIMITS[key]}")
            stats[key] = error
        stats.update(check_layout(metric, actual, reference, 200, target))

        inputs = ["--nodes", str(folder / "nodes.tsv"), "--graph", str(out / "graph.tsv")]
        replay = run_cli(command, folder, metric+"-roundtrip", inputs, dims, 200, init)
        repeated = read_points(replay / "results.tsv", header)
        require(np.array_equal(actual, repeated), f"{metric}: graph roundtrip changed coordinates")
        require((out / "graph.tsv").read_bytes() == (replay / "graph.tsv").read_bytes(),
                f"{metric}: graph roundtrip changed edges")
        cases[metric] = dict(stats, components=dims, epochs=200, graph_roundtrip_exact=True)

    graph, target = ring_fixture()
    edges = sparse.triu(graph, k=1, format="coo")
    edge_file = folder / "edges.tsv"
    write_table(edge_file, EDGE_HEADER,
                ([IDS[i], IDS[j], float(w)] for i, j, w in zip(edges.row, edges.col, edges.data)))
    inputs = ["--nodes", str(folder / "nodes.tsv"), "--graph", str(edge_file)]
    for dims in (2, 3):
        initial = random.uniform(-3, 3, (N, dims)).astype(np.float32)
        initial_file = folder / f"initial-{dims}.tsv"
        header = coordinates_header(dims)
        write_points(initial_file, header, initial)
        init = ["--init", "supplied", "--initial", str(initial_file)]
        for epochs in (2, 200):
            name = f"ring-{dims}d-{epochs}"
            # No feature data enter this optimizer check.
            expected = reference_layout(None, graph, initial, dims, epochs)
            out = run_cli(command, folder, name, inputs, dims, epochs, init)
            actual = read_points(out / "results.tsv", header)
            stats = check_edges(out / "graph.tsv", graph, LIMITS["max_abs_weight_supplied"])
            stats.update(check_layout(name, actual, expected, epochs, target))
            cases[name] = dict(stats, components=dims, epochs=epochs)
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), f"Choose a new report path: {args.report}")
    require(version("umap-learn") == "0.5.3", "Install umap-learn==0.5.3 for this verifier")
    java, jar = args.java.resolve(strict=True), args.jar.resolve(strict=True)
    digest = hashlib.sha256(jar.read_bytes()).hexdigest()
    command = [str(java), "-jar", str(jar), "cell-embed", "--method", "umap", "--engine", "java"]
    with TemporaryDirectory(prefix="native umap ") as work:
        cases = check(command, Path(work))
    require(hashlib.sha256(jar.read_bytes()).hexdigest() == digest, "JAR changed during checks")
    report = {"status": "PASS", "reference": "umap-learn==0.5.3", "jar_sha256": digest,
              "fixture": "synthetic", "rows": N, "neighbors_including_self": K, "seed": SEED,
              "all_repeats_byte_identical": True, "limits": LIMITS, "cases": cases}
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS: native UMAP reference checks. Report", args.report)


if __name__ == "__main__":
    main()
