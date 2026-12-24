#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Java WNN -> UMAP against independent Seurat, uwot and umap-learn results."""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import tempfile

for var in ("NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

try:
    import numpy as np
    from scipy.sparse import triu
    from umap.umap_ import fuzzy_simplicial_set
except ImportError as exc:
    print("SKIP3. Install the Python comparison dependencies from docs/literature/umap-knn.md.", exc)
    raise SystemExit(3)

HERE = Path(__file__).resolve().parent
UWOT = HERE / "uwot_knn.R"
SEURAT = HERE.parent / "seurat-wnn" / "reference.R"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path, header):
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        require(next(rows) == header.split(), f"Wrong columns in {path.name}")
        return list(rows)


def execute(args, expected=0):
    if "-jar" in args:
        args = [*args, "--no-config", "--no-log"]
    process = subprocess.run(list(map(str, args)), capture_output=True, text=True, errors="replace")
    if process.returncode == 3 and expected == 0:
        print("SKIP3. Restore the reference software and inputs.", process.stderr[-500:])
        raise SystemExit(3)
    require(process.returncode == expected, f"Unexpected exit {process.returncode} {process.stderr[-1000:]}")


def read_graph(directory, ids):
    rows = read(directory / "graph.tsv", "source target weight")
    positions = {cell: i for i, cell in enumerate(ids)}
    edges = {(positions[a], positions[b]): float(w) for a, b, w in rows}
    require(len(edges) == len(rows) and all(a < b for a, b in edges), "Duplicate or reversed edge")
    bands = read(directory / "bandwidths.tsv", "obs_id sigma rho")
    require([r[0] for r in bands] == ids, "Bandwidth order")
    return edges, np.array([r[1:] for r in bands], dtype=float)


def learn_graph(ids, ranked, connectivity, mix):
    n = len(ids)
    k = len(ranked) // n
    positions = {cell: i for i, cell in enumerate(ids)}
    idx = np.array([positions[r[2]] for r in ranked], dtype=np.int32).reshape(n, k)
    d = np.array([float(r[3]) for r in ranked], dtype=np.float32).reshape(n, k)
    graph, sigma, rho = fuzzy_simplicial_set(
        np.empty((n, 1), dtype=np.float32), k + 1, np.random.RandomState(42), "euclidean", {},
        knn_indices=np.column_stack((np.arange(n, dtype=np.int32), idx)),
        knn_dists=np.column_stack((np.zeros(n, dtype=np.float32), d)),
        local_connectivity=connectivity, set_op_mix_ratio=mix,
    )[:3]
    graph = triu(graph, k=1, format="coo")
    edges = {(int(i), int(j)): float(w) for i, j, w in zip(graph.row, graph.col, graph.data)}
    return edges, np.column_stack((sigma, rho))


def compare(command, rscript, folder, ranked_path, mode, connectivity, mix):
    ranked = read(ranked_path, "cell rank neighbor distance")
    ids = [r[0] for r in ranked if r[1] == "1"]
    n = len(ids)
    k = len(ranked) // n
    dest = folder / mode
    layout = [*command, "cell-embed", "--method", "umap", "--engine", "java",
              "--init", "random", "--epochs", "100", "--seed", "42"]
    execute([*layout, "--knn", ranked_path, "--knn-mode", mode, "--local-connectivity", connectivity,
             "--set-op-mix-ratio", mix, "--out", dest])
    actual, bands = read_graph(dest, ids)
    meta = (dest / "manifest.yaml").read_text(encoding="utf-8").splitlines()
    checks = [f"knn_mode: {mode}", f"knn_sha256: {sha(ranked_path)}", f"nonself_neighbors: {k}",
              f"effective_neighbors: {k + int(mode == 'umap-learn')}"]
    if mode == "uwot":
        ref = folder / "original"
        ref.mkdir()
        execute([rscript, "--vanilla", UWOT, ranked_path, connectivity, mix, ref])
        expected, reference = read_graph(ref, ids)
        failures = int((ref / "failures.txt").read_text())
        checks.append(f"bandwidth_fallbacks: {failures}")
        if failures:
            require("did not converge" in (dest / "WARNINGS.md").read_text(), "Missing fallback warning")
        tolerance = 2e-7
    else:
        expected, reference = learn_graph(ids, ranked, connectivity, mix)
        failures = None
        tolerance = 3e-5
    require(all(s in meta for s in checks), "Wrong effective k, convention, fallback count or checksum")
    require(actual and actual.keys() == expected.keys(),
            f"{mode} edge set differs in {len(actual.keys() ^ expected.keys())} places")
    max_weight = max(abs(actual[key] - w) for key, w in expected.items())
    sigma, rho = np.max(np.abs(bands - reference), axis=0).tolist()
    require(np.isfinite(bands).all() and np.isfinite(list(actual.values())).all(), "Nonfinite values")
    require(max(max_weight, sigma, rho) <= tolerance, f"{mode} {max_weight=}, {sigma=}, {rho=}")
    points = read(dest / "results.tsv", "obs_id UMAP1 UMAP2")
    require([r[0] for r in points] == ids and np.isfinite(np.array([r[1:] for r in points], float)).all(),
            "Missing or reordered coordinates")
    replay = folder / (mode + "-replay")
    execute([*layout, "--nodes", dest / "nodes.tsv", "--graph", dest / "graph.tsv", "--out", replay])
    require(all(sha(dest / name) == sha(replay / name)
                for name in ("graph.tsv", "initial.tsv", "results.tsv", "nodes.tsv")), "Replay mismatch")
    result = dict(rows=n, supplied_ranks=k, edges=len(actual), connectivity=connectivity, mix=mix,
                  max_abs_weight=max_weight, max_abs_sigma=sigma, max_abs_rho=rho,
                  bandwidth_fallbacks=failures, absolute_tolerance=tolerance, identical_edge_set=True,
                  identical_java_replay=True)
    print(folder.name, mode, result, flush=True)
    return result


def wnn(command, source, dest, name):
    k, size = (8, 25) if name == "raw" else (20, 200)
    settings = []
    if name in ("p187", "liver"):
        settings.extend(["--second-dims", "2:50"])
    if name == "raw":
        settings.extend(["--l2", "false", "--prune", "0.2", "--sd-scale", "1.4"])
    for key in ("first", "second", "first-knn", "second-knn"):
        settings.extend(["--" + key, source / (key + ".tsv")])
    execute([*command, "seurat-groups", "wnn", *settings, "--k", k, "--range", size, "--out", dest])
    columns = "cell rank neighbor distance"
    ranks = read(dest / "neighbors.tsv", columns)
    upstream = read(source / "neighbors.tsv", columns)
    require([r[:3] for r in ranks] == [r[:3] for r in upstream], "Seurat ranks changed")
    error = max(abs(float(a[3])-float(b[3])) for a, b in zip(ranks, upstream))
    require(error <= 3e-8, "Distance disagreement with Seurat")
    return dict(matched_ranks=len(ranks), max_abs_wnn_distance=error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "rscript", "reference", "report"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--liver", action="store_true", help="Also check the 512-cell P187 reductions")
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report path")
    require(version("umap-learn") == "0.5.3", "Use umap-learn 0.5.3")
    digest = sha(args.jar)
    cmd = [args.java, "-jar", args.jar]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="wnn-umap-") as tmp:
        root = Path(tmp)
        for name in ["p082", "p187", "raw"] + (["liver"] if args.liver else []):
            source = args.reference / name
            dest = root / name
            dest.mkdir()
            result = wnn(cmd, source, dest / "joint", name)
            result["input"] = "P187 subset" if name == "liver" else "synthetic"
            table = dest / "joint" / "neighbors.tsv"
            lc, mix = (0.65, 0.4) if name == "raw" else (1.0, 1.0)
            for mode in ("uwot", "umap-learn"):
                result[mode] = compare(cmd, args.rscript, dest, table, mode, lc, mix)
            cases[name] = result
        # Test late corruption and a missing input. Both must withhold the embedding.
        bad = root / "bad.tsv"
        bad.write_bytes(table.read_bytes() + b"missing\t1\tinvalid\t1.0\n")
        for code, path in [(2, bad), (3, root / "missing.tsv")]:
            dest = root / f"exit-{code}"
            execute([*cmd, "cell-embed", "--method", "umap", "--engine", "java", "--knn", path,
                     "--knn-mode", "uwot", "--out", dest], expected=code)
            require(not (dest / "results.tsv").exists(), "Invalid run published coordinates")
            if code == 3:
                require("Required action" in (dest / "WARNINGS.md").read_text(), "No skip guidance")
    require(sha(args.jar) == digest, "JAR changed during validation")
    report = dict(cases=cases, jar_sha256=digest, verifier_sha256=sha(Path(__file__)),
                  r_verifier_sha256=sha(UWOT), seurat_generator_sha256=sha(SEURAT),
                  references=["uwot 0.2.5", "umap-learn 0.5.3", "Seurat 5.6.0"],
                  failure_exit_checks=[2, 3], scope="Same ranked distances for both graph engines. Java layout replay only.")
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
