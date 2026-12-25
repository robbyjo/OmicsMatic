#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java UMAT graphs to the pinned, locally supplied umat_neighbors function.

Uses synthetic numerical representations only. A second Java command checks
layout replay from the exported graph. It does not test Python layout parity.
"""
import argparse
import ast
import csv
from hashlib import sha256
from importlib.metadata import version, PackageNotFoundError
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

SOURCE = "f856d6fa6e79e2dd93dd1edfed508f9604cd46e9c2ffe2e8e6d719530dfedcad"
PINNED = {"numpy": "1.26.4", "scipy": "1.13.1", "scanpy": "1.10.4",
          "anndata": "0.10.9", "umap-learn": "0.5.7"}
TOL = {"connectivities": 3e-5, "distances": 2e-11}
SEED = 123456
ORDER = ("s8", "s1", "s5", "s7", "s4", "s3", "s6", "s2")


class Unavailable(Exception):
    pass


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_reference(path):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == SOURCE, "Supply the exact pinned upstream script")
    functions = [f for f in ast.parse(raw).body
                 if isinstance(f, ast.FunctionDef) and f.name == "umat_neighbors"]
    require(len(functions) == 1 and not functions[0].decorator_list, "Expected one umat_neighbors function")
    # Never import or execute the source module, its setup code or its CLI.
    namespace = {"np": np, "sp": sp, "sc": sc, "__builtins__": {"zip": zip, "print": print}}
    exec(compile(ast.Module(body=functions, type_ignores=[]), path.name, "exec"), namespace)
    return namespace["umat_neighbors"]


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def rows(path, header):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        require(next(reader, None) == header, f"Unexpected header in {path.name}")
        for row in reader:
            require(len(row) == len(header), f"Wrong column count in {path.name}")
            yield row


def run(args, folder, method, output, *options):
    cmd = [args.java, "-jar", args.jar, "cell-embed", "--method", method, "--engine", "java",
           "--init", "random", "--epochs", "30", *options, "--out", output, "--no-log", "--no-config"]
    p = subprocess.run(list(map(str, cmd)), cwd=folder, stdin=subprocess.DEVNULL, capture_output=True,
                       text=True, encoding="utf-8", errors="replace", timeout=300)
    detail = (p.stdout + p.stderr)[-1200:]
    if p.returncode == 3:
        raise Unavailable(f"{method} skipped. Restore the reported prerequisite. {detail}")
    require(p.returncode == 0, f"{method} exited {p.returncode}. {detail}")


def check_matrix(path, ids, expected, key):
    import numpy as np
    symmetric = key == "connectivities"
    index = {name: i for i, name in enumerate(ids)}
    require(np.isfinite(expected).all() and np.min(expected) >= 0 and not np.any(np.diag(expected)),
            f"Invalid {key} reference")
    if symmetric:
        require(np.array_equal(expected, expected.T), "Asymmetric reference graph")
    received = np.zeros_like(expected, dtype=np.float64)
    for first, second, text in rows(path, ["source", "target", "weight" if symmetric else "distance"]):
        i, j = index[first], index[second]
        x = float(text)
        require(i != j and (not symmetric or i < j) and received[i, j] == 0, f"Invalid {key} edge {i},{j}")
        require(np.isfinite(x) and x > 0, f"Invalid {key} value at {i},{j}")
        received[i, j] = x
        if symmetric:
            received[j, i] = x
    missing = np.count_nonzero((expected > 0) & (received == 0))
    extra = np.count_nonzero((received > 0) & (expected == 0))
    require(missing == extra == 0, f"{key} support differs. Missing {missing} and extra {extra} entries")
    # Include all absent edges, both directions and the diagonal.
    delta = np.abs(received - expected)
    error = float(np.max(delta))
    at = np.unravel_index(np.argmax(delta), delta.shape)
    require(error <= TOL[key], f"{key} at {at} differs by {error}, above {TOL[key]}")
    count = int(np.count_nonzero(received)) // (2 if symmetric else 1)
    require(count > 0, f"Unexpected empty {key}")
    return count, error


def reference(original, x, ids, stages, order, pcs, k):
    def dataset(mask):
        data = ad.AnnData(X=np.zeros((int(mask.sum()), 1)))
        data.obs_names = np.asarray(ids)[mask]
        data.obs["stage_id"] = stages[mask]
        data.obsm["X_pca_harmony"] = x[mask].copy()
        return data

    data = dataset(np.ones(len(ids), dtype=bool))
    result = original(order, data, n_neighbors=k, n_pcs=pcs, rand=SEED)
    require(list(result.obs_names) == ids, "Reference changed observation order")
    matrices = {key: result.obsp[key].toarray() for key in TOL}

    # Independently inspect each earlier pair before its shared stage gets
    # overwritten. Count strictly positive entries that must disappear.
    removed = {key: 0 for key in TOL}
    for first, middle in zip(order[:-2], order[1:-1]):
        mask = np.isin(stages, [first, middle])
        pair = dataset(mask)
        sc.pp.neighbors(pair, n_neighbors=k, n_pcs=pcs, use_rep="X_pca_harmony", random_state=SEED)
        local = np.flatnonzero(stages[mask] == middle)
        full = np.flatnonzero(stages == middle)
        for key in TOL:
            before = pair.obsp[key].toarray()[np.ix_(local, local)]
            after = matrices[key][np.ix_(full, full)]
            lost = (before > 0) & (after == 0)
            removed[key] += int(np.count_nonzero(np.triu(lost, 1) if key == "connectivities" else lost))
    require(all(removed.values()), "Control lacks a positive-to-zero overwrite")
    return matrices, removed


def check_replay(args, folder, ids):
    graph = folder / "umat"
    require([r[0] for r in rows(graph / "nodes.tsv", ["obs_id"])] == ids, "Node order changed")
    run(args, folder, "umap", "replay", "--nodes", graph / "nodes.tsv", "--graph", graph / "graph.tsv",
        "--min-dist", "0.5", "--seed", SEED)
    for name in ["initial.tsv", "results.tsv"]:
        points = list(rows(folder / "replay" / name, ["obs_id", "UMAP1", "UMAP2"]))
        require([r[0] for r in points] == ids, f"Wrong layout order in {name}")
        values = np.asarray([r[1:] for r in points], dtype=float)
        require(np.isfinite(values).all() and (np.ptp(values, axis=0) > 0).all(), f"Invalid {name} layout")
        with (graph / name).open(encoding="utf-8", newline="") as f:
            reader = csv.reader(f, delimiter="\t", strict=True)
            require(next(reader, None) in (["obs_id", "UMAT1", "UMAT2"], ["obs_id", "UMAP1", "UMAP2"]),
                    f"Wrong layout header in {name}")
            require(list(reader) == points, f"Java graph replay differs in {name}")


def check_case(args, original, name, sizes, k, dims, pcs):
    folder = args.out / name
    folder.mkdir()
    order = ORDER[:len(sizes)]
    rng = np.random.default_rng(SEED + len(order))
    stages = rng.permutation(np.repeat(order, sizes))
    ids = [f"r{i:04}" for i in rng.permutation(len(stages))]
    x = rng.normal(size=(len(ids), dims))
    columns = [f"PC{i + 1}" for i in range(dims)]
    write(folder / "matrix.tsv", ["obs_id", *columns], ([key, *map(float, row)] for key, row in zip(ids, x)))
    write(folder / "labels.tsv", ["obs_id", "stage_id"], zip(ids, stages))
    (folder / "order.txt").write_text("\n".join(order) + "\n", encoding="utf-8", newline="\n")
    if pcs is None:
        # Exact binary fractions put the eighth PC exactly at 0.5.
        ratios = np.full(dims, 1.0 / dims)
        pcs = int(np.sum(np.cumsum(ratios) < 0.5))
        require(pcs == 7 and np.cumsum(ratios)[pcs] == 0.5, "Missing strict half-variance boundary")
        write(folder / "ratios.tsv", ["component", "variance_ratio"], zip(columns, ratios))
        option = ["--variance-ratios", "ratios.tsv"]
    else:
        option = ["--pcs", pcs]
    matrices, removed = reference(original, x, ids, stages, order, pcs, k)
    run(args, folder, "umat", "umat", "--matrix", "matrix.tsv", "--stages", "labels.tsv",
        "--stage-order", "order.txt", "--neighbors", k, *option)
    edges, graph_error = check_matrix(folder / "umat/graph.tsv", ids, matrices["connectivities"], "connectivities")
    distances, dist_error = check_matrix(folder / "umat/distances.tsv", ids, matrices["distances"], "distances")
    check_replay(args, folder, ids)
    pairs = [a + b for a, b in zip(sizes, sizes[1:])]
    return dict(stage_sizes=sizes, observations=len(ids), requested_neighbors=k, input_pcs=dims,
                pc_option=option[0], selected_pcs=pcs, adjacent_pairs=len(pairs),
                effective_neighbors=[k if k <= n else 1 + n // 2 for n in pairs],
                unordered_edges=edges, directed_distances=distances, overwritten_to_zero=removed,
                max_abs_weight_error=graph_error, max_abs_distance_error=dist_error,
                identical_support=True, identical_java_layout_replay=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "upstream", "out"):
        parser.add_argument("--" + name, type=lambda p: Path(p).resolve(), required=True)
    args = parser.parse_args()
    args.java = shutil.which(args.java)
    if not args.java or not args.jar.is_file() or not args.upstream.is_file():
        raise Unavailable("Supply Java, the executable JAR and the pinned local script with --java, --jar and --upstream")
    versions = {key: version(key) for key in PINNED}
    if versions != PINNED or platform.python_version() != "3.12.14":
        raise Unavailable(f"Restore Python 3.12.14 and the reference versions {PINNED}")
    versions.update(python=platform.python_version(), sklearn=version("scikit-learn"), numba=version("numba"))
    args.out.mkdir(parents=True)
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["NUMBA_CACHE_DIR"] = str(args.out / "numba-cache")
    os.environ["MPLCONFIGDIR"] = str(args.out / "matplotlib")
    global np, sp, sc, ad
    import numpy as np
    import scipy.sparse as sp
    import scanpy as sc
    import anndata as ad

    original = load_reference(args.upstream)
    cases = {}
    for name, sizes, k, dims, pcs in [
            ("six", [78, 70, 81, 73, 85, 74], 100, 14, 10),
            ("eight", [76, 83, 75, 82, 70, 84, 79, 72], 100, 16, None),
            ("small", [9, 8, 7], 20, 11, 8)]:
        cases[name] = check_case(args, original, name, sizes, k, dims, pcs)
        print(name, cases[name], flush=True)
    report = dict(reference_function="umat_neighbors", source_sha256=SOURCE, versions=versions,
                  scope="Synthetic PC matrices. Upstream graphs and distances. Java-only layout replay.",
                  seed=SEED, epochs=30, init="random", min_dist=0.5, absolute_tolerance=TOL, cases=cases,
                  totals={key: sum(c[key] for c in cases.values())
                          for key in ("observations", "adjacent_pairs", "unordered_edges", "directed_distances")})
    with (args.out / "comparisons.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    try:
        main()
    except (ImportError, PackageNotFoundError, Unavailable) as error:
        print(f"SKIP3. {error}. Restore the pinned runtime and retry in a new directory.", file=sys.stderr)
        sys.exit(3)
    except (OSError, KeyError, ValueError, SyntaxError, subprocess.SubprocessError) as error:
        print(f"FAIL2. {error}. Review the inputs and diagnostics, then retry in a new directory.", file=sys.stderr)
        sys.exit(2)
