#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native UMAP projection against unmodified umap-learn 0.5.3.

Use Python 3.11 and the pinned comparison environment. Run with --java PATH
--jar PATH --report NEW.json. All data are synthetic. Each Java run gets
the actual reference layout from UMAP.fit. No reference is refitted in Java.
"""
import argparse
import csv
import hashlib
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
for name in ("NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

PACKAGES = {
    "umap-learn": "0.5.3", "numpy": "1.26.4", "scipy": "1.11.4",
    "scikit-learn": "1.3.2", "numba": "0.59.1", "pynndescent": "0.5.13",
}
COMMIT = "a37753e9be2967910c79cb657211787c5834a480"
# LF source bytes in the 0.5.3 sdist and the corresponding upstream commit.
SOURCES = {
    "umap_.py": "bf55118ff27497c7df8bc1c6549738077ef8dba79fe40e3d87d67dd71f7c67a6",
    "distances.py": "65a7a11ef252818849cb2dbd323eac301f05e474e8b015d9eb693f14f0d3bb22",
    "layouts.py": "6358f0830b7e31f6e537a268e7bc1b0ed334453f934f39cd624aa1e276a706fc",
    "utils.py": "05fe407d2125904ed80a5ce8985a5101965f1074ed353d149b532a22e67af134",
}
LIMITS = {
    "max_abs_distance": 2e-6,
    "max_abs_sigma": 3e-5,
    "max_abs_rho": 2e-6,
    "max_abs_weight": 3e-5,
    "max_abs_initial": 5e-4,
    "max_abs_coordinate_2_epochs": 5e-4,
    "min_group_purity_at_7": 0.90,
    "min_input_recall_at_7": 0.35,
    "min_native_vs_reference_overlap_at_7": 0.70,
    "max_input_recall_loss_vs_reference": 0.15,
}

N, Q, K = 64, 24, 8
DATA_SEED, FIT_SEED, TRANSFORM_SEED = 914, 317, 42
REF = [f"ref_{(17*i) % N:03d}" for i in range(N)]
QUERY = [f"q_{(7*i) % Q:03d}" for i in range(Q)]
NEIGHBOR_HEADER = ["obs_id", "rank", "neighbor", "distance", "weight", "retained"]
OUTPUTS = ("results.tsv", "initial.tsv", "bandwidths.tsv", "neighbors.tsv")


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_runtime():
    if sys.version_info[:2] != (3, 11):
        raise ImportError("Use Python 3.11")
    for package, expected in PACKAGES.items():
        actual = version(package)
        if actual != expected:
            raise ImportError(f"Use {package}=={expected}, found {actual}")
    root = Path(import_module("umap").__file__).resolve().parent
    for name, expected in SOURCES.items():
        source = Path(import_module("umap." + name[:-3]).__file__).resolve()
        require(source == root / name, f"Unexpected module path for {name}")
        actual = hashlib.sha256(source.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        require(actual == expected, f"Restore the 0.5.3 source for {name}")


def write_matrix(path, ids, fields, values):
    with path.open("x", encoding="utf-8", newline="") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(["obs_id", *fields])
        for label, row in zip(ids, values, strict=True):
            table.writerow([label, *map(float, row)])


def read_table(path, header):
    require(path.is_file(), f"Missing output {path.name}")
    with path.open(encoding="utf-8", newline="") as stream:
        table = csv.reader(stream, delimiter="\t", strict=True)
        require(next(table, None) == header, f"{path.name}: expected {header}")
        rows = list(table)
    require(all(len(row) == len(header) for row in rows), f"{path.name}: ragged rows")
    return rows


def read_query(path, fields):
    rows = read_table(path, ["obs_id", *fields])
    require([r[0] for r in rows] == QUERY, f"{path.name}: unexpected query ID or order")
    values = np.asarray([r[1:] for r in rows], dtype=np.float64)
    require(np.isfinite(values).all(), f"{path.name}: nonfinite values")
    return values


def fixture(metric):
    rng = np.random.RandomState(DATA_SEED)
    labels = np.arange(N + Q) % 4
    points = 3.5 * np.eye(4, 6)[labels] + rng.normal(0, 0.42, (N + Q, 6))
    # Binary-exact features reduce drift from different dot-product implementations.
    points = (np.rint(points * 512) / 512).astype(np.float32)
    if metric == "precomputed":
        # A different feature weighting makes this case a separate distance matrix.
        scaled = points.astype(np.float64) * np.array([1.0, 1.5, 0.8, 1.2, 2.0, 0.6])
        distances = np.linalg.norm(scaled[:, None, :] - scaled[None, :, :], axis=2)
        return distances[:N, :N].astype(np.float32), distances[N:, :N].astype(np.float32), REF
    if metric == "euclidean":
        # Include both equal and unequal query/reference indices at distance zero.
        points[N:N+4] = points[[0, 5, 10, 15]]
    return points[:N].copy(), points[N:].copy(), [f"x{i}" for i in range(points.shape[1])]


def upstream(x, query, metric, dims, epochs):
    model = umap.UMAP(
        n_neighbors=K, n_components=dims, metric=metric, n_epochs=epochs,
        random_state=FIT_SEED, transform_seed=TRANSFORM_SEED, n_jobs=1,
        init="random", min_dist=0.1, spread=1.0, local_connectivity=1.0,
    ).fit(x.copy())
    reference = model.embedding_.copy()
    require(reference.shape == (N, dims) and np.isfinite(reference).all(), "Invalid fitted map")
    projected = model.transform(query.copy())
    require(projected.shape == (Q, dims) and np.isfinite(projected).all(), "Invalid projection")
    require(np.array_equal(reference, model.embedding_), "Upstream transform changed the reference")
    # Ask the actual estimator for its pre-pruning bipartite graph. Compute the
    # starting positions independently of the native graph and the SGD output.
    model.transform_mode = "graph"
    graph = model.transform(query.copy()).tocoo()
    require(np.array_equal(reference, model.embedding_), "Graph transform changed the reference")
    require(graph.shape == (Q, N) and graph.nnz == Q * K, "Unexpected graph shape or degree")
    csr = graph.tocsr()
    csr.eliminate_zeros()
    initial = core.init_graph_transform(csr, reference)
    require(np.isfinite(initial).all(), "Invalid initial coordinates")

    if metric == "precomputed":
        matrix = query
    else:
        require(model._small_data, "Expected exact search on the reference")
        matrix = pairwise_distances(query, x, metric=model._input_distance_func)
    order = np.argsort(matrix, axis=1)
    ranked = np.take_along_axis(matrix, order[:, :K+1], axis=1).astype(np.float32)
    require(np.all(np.diff(ranked, axis=1) > 0), "Tie within the tested ranks or at cutoff")
    distances = np.ascontiguousarray(ranked[:, :K])
    indices = order[:, :K]
    require(np.array_equal(graph.row, np.repeat(np.arange(Q), K)), "Unexpected graph row order")
    require(np.array_equal(graph.col.reshape(Q, K), indices), "Reference ranking differs from graph")
    sigma, rho = core.smooth_knn_dist(distances, float(K), local_connectivity=0.0)
    weights = graph.data.reshape(Q, K)
    steps = epochs // 3
    retained = weights >= weights.max() / float(steps)
    require(np.any(retained), "No reference edges survived pruning")
    if steps == 2:
        require(np.any(~retained), "Short example must exercise edge pruning")
        require(np.any(projected != initial), "Short example must exercise optimization")
    return reference, projected, initial, indices, distances, weights, retained, sigma, rho


def run_cli(command, folder, paths, metric, dims, epochs):
    inputs = {p.name: digest(p) for p in paths}
    args = [*command, "--matrix", str(paths[0]), "--query", str(paths[1]),
            "--reference-embedding", str(paths[2]), "--metric", metric, "--components", str(dims),
            "--neighbors", str(K), "--epochs", str(epochs), "--transform-seed", str(TRANSFORM_SEED)]
    for label in ("fit", "repeat"):
        out = folder / label
        proc = subprocess.run([*args, "--out", str(out), "--no-config", "--no-log"],
                              cwd=folder, capture_output=True, timeout=180)
        if proc.returncode:
            details = (proc.stdout + proc.stderr).decode("utf-8", errors="replace")
            raise RuntimeError(f"Projection exited {proc.returncode}: {details[-1500:]}")
        require(inputs == {p.name: digest(p) for p in paths}, "Projection modified its inputs")
        require(all((out / leaf).is_file() for leaf in OUTPUTS), "Incomplete native output")
    hashes = {leaf: digest(folder / "fit" / leaf) for leaf in OUTPUTS}
    require(hashes == {leaf: digest(folder / "repeat" / leaf) for leaf in OUTPUTS},
            "Repeated projection changed an output table")
    return folder / "fit", inputs, hashes


def max_error(actual, expected, key):
    error = float(np.max(np.abs(actual.astype(np.float64) - expected)))
    require(error <= LIMITS[key], f"{key} {error} exceeds {LIMITS[key]}")
    return error


def check_graph(out, indices, distances, weights, retained, sigma, rho):
    bandwidths = read_query(out / "bandwidths.tsv", ["sigma", "rho"])
    rows = read_table(out / "neighbors.tsv", NEIGHBOR_HEADER)
    require(len(rows) == Q * K, "Incomplete neighbor table")
    actual = np.empty((Q, K, 2))
    for pos, row in enumerate(rows):
        i, j = divmod(pos, K)
        require(row[:3] == [QUERY[i], str(j + 1), REF[indices[i, j]]],
                f"Incorrect query, rank or reference at {i}, {j}: {row}")
        actual[i, j] = [float(row[3]), float(row[4])]
        require(row[5] == ("true" if retained[i, j] else "false"),
                f"Incorrect retained flag at {i}, {j}")
    require(np.all(actual[:, :, 0] >= 0), "Negative distance")
    require(np.all((actual[:, :, 1] > 0) & (actual[:, :, 1] <= 1)), "Bad membership")
    return {
        "ranked_edges": len(rows), "retained_edges": int(retained.sum()),
        "max_abs_distance": max_error(actual[:, :, 0], distances, "max_abs_distance"),
        "max_abs_weight": max_error(actual[:, :, 1], weights, "max_abs_weight"),
        "max_abs_sigma": max_error(bandwidths[:, 0], sigma, "max_abs_sigma"),
        "max_abs_rho": max_error(bandwidths[:, 1], rho, "max_abs_rho"),
    }


def overlap(a, b):
    return float(np.mean(np.any(a[:, :, None] == b[:, None, :], axis=2)))


def compare_positions(native, projected, reference, indices, steps):
    delta = native - projected
    result = {"max_abs_coordinate": float(np.max(np.abs(delta))),
              "coordinate_rmse": float(np.sqrt(np.mean(delta ** 2)))}
    if steps == 2:
        max_error(native, projected, "max_abs_coordinate_2_epochs")
        return result
    # Anchors are fixed in the same coordinate frame. Evaluate proximity to
    # those anchors, not a new graph computed solely among the query points.
    nearest = []
    for label, coords in (("native", native), ("reference", projected)):
        d = pairwise_distances(coords.astype(np.float64), reference.astype(np.float64))
        near = np.argsort(d, axis=1)[:, :7]
        nearest.append(near)
        purity = float(np.mean(near % 4 == np.arange(Q)[:, None] % 4))
        recall = overlap(indices[:, :7], near)
        result[label] = {"group_purity_at_7": purity, "input_recall_at_7": recall}
        require(purity >= LIMITS["min_group_purity_at_7"], f"{label}: poor purity {purity}")
        require(recall >= LIMITS["min_input_recall_at_7"], f"{label}: poor input recall {recall}")
    shared = overlap(*nearest)
    result["native_vs_reference_overlap_at_7"] = shared
    require(shared >= LIMITS["min_native_vs_reference_overlap_at_7"], f"Low anchor overlap {shared}")
    loss = result["reference"]["input_recall_at_7"] - result["native"]["input_recall_at_7"]
    require(loss <= LIMITS["max_input_recall_loss_vs_reference"], f"Input recall loss {loss}")
    return result


def check_case(command, folder, metric, dims, epochs):
    folder.mkdir()
    x, query, features = fixture(metric)
    reference, projected, initial, indices, distances, weights, retained, sigma, rho = upstream(
        x, query, metric, dims, epochs)
    axes = [f"UMAP{j+1}" for j in range(dims)]
    paths = [folder / name for name in ("reference.tsv", "query.tsv", "embedding.tsv")]
    write_matrix(paths[0], REF, features, x)
    write_matrix(paths[1], QUERY, features, query)
    write_matrix(paths[2], REF, axes, reference)
    out, inputs, outputs = run_cli(command, folder, paths, metric, dims, epochs)
    stats = check_graph(out, indices, distances, weights, retained, sigma, rho)
    start = read_query(out / "initial.tsv", axes)
    stats["max_abs_initial"] = max_error(start, initial, "max_abs_initial")
    native = read_query(out / "results.tsv", axes)
    stats.update(compare_positions(native, projected, reference, indices, epochs // 3))
    return dict(stats, components=dims, metric=metric, fit_epochs=epochs, transform_epochs=epochs // 3,
                input_sha256=inputs, output_sha256=outputs,
                upstream_projected_f32_sha256=hashlib.sha256(projected.astype("<f4").tobytes()).hexdigest())


def main():
    global np, pairwise_distances, umap, core
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report path")
    if not args.report.parent.is_dir():
        raise FileNotFoundError("Missing report directory")
    java, jar = args.java.resolve(strict=True), args.jar.resolve(strict=True)
    script = Path(__file__).resolve(strict=True)
    before = (digest(jar), digest(script))
    command = [str(java), "-jar", str(jar), "cell-embed", "--method", "umap", "--engine", "java"]
    cases = {}
    with TemporaryDirectory(prefix="umap-project-") as root:
        folder = Path(root).resolve()
        os.environ["NUMBA_CACHE_DIR"] = str(folder / "numba")
        check_runtime()
        import numpy as np
        from sklearn.metrics import pairwise_distances
        import umap
        from umap import umap_ as core
        for metric, dims in (("euclidean", 2), ("cosine", 3), ("precomputed", 2)):
            for epochs in (6, 200):
                name = f"{metric}-{dims}d-{epochs}"
                print("Checking", name, flush=True)
                cases[name] = check_case(command, folder / name, metric, dims, epochs)
        check_runtime()
    require(before == (digest(jar), digest(script)), "JAR or verifier changed during checks")
    report = dict(status="PASS", reference="umap-learn==0.5.3", source_revision=COMMIT,
                  sources_lf_sha256=SOURCES, versions=dict(PACKAGES, python=sys.version.split()[0]),
                  jar_sha256=before[0], verifier_sha256=before[1], synthetic=True,
                  reference_rows=N, query_rows=Q, neighbors=K, data_seed=DATA_SEED,
                  fit_seed=FIT_SEED, transform_seed=TRANSFORM_SEED,
                  all_repeats_byte_identical=True, inputs_unchanged=True, limits=LIMITS,
                  ranked_edges=sum(c["ranked_edges"] for c in cases.values()),
                  retained_edges=sum(c["retained_edges"] for c in cases.values()),
                  projected_rows=Q * len(cases), cases=cases)
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS. Native projection checks", args.report)


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, ImportError, PackageNotFoundError) as exc:
        print(f"SKIP3. {exc}. Restore the locked environment, inputs and access.", file=sys.stderr)
        sys.exit(3)
    except (AssertionError, RuntimeError, ValueError, OSError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Check the build, sources and inputs. Use a new report.", file=sys.stderr)
        sys.exit(2)
