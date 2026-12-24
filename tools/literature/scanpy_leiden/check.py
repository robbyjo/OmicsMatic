#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit native Leiden partitions against analytical graphs and the original Python solver."""
import argparse
from collections import Counter
import csv
from hashlib import file_digest
from importlib.metadata import version
import json
import math
from pathlib import Path
import subprocess
import tempfile

import h5py
import igraph as ig
import leidenalg as la
import numpy as np
from scipy.sparse import csr_matrix, triu


PBMC = "e71d41e737c941559b7c57c9243bdb3d2c889c2adfdf00e3422ac6b46783676f"
GRID = (1e-9, 1e-7, 1e-5, 0.0001, 0.001, 0.005, 0.01, 0.05, 0.1, 0.5)
PARTITIONS = {"rb": la.RBConfigurationVertexPartition, "cpm": la.CPMVertexPartition}
CUTOFF = 20


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def close(value, expected, label):
    check(math.isclose(value, expected, rel_tol=1e-10, abs_tol=2e-9),
          f"{label} received {value}, expected {expected}")


def read(path, header):
    with path.open(encoding="utf-8", newline="") as f:
        table = csv.DictReader(f, delimiter="\t")
        check(table.fieldnames == header.split(), f"Unexpected header in {path.name}")
        rows = list(table)
    check(rows and all(None not in r and None not in r.values() for r in rows),
          f"Missing or malformed rows in {path.name}")
    return rows


def pbmc(path):
    check(digest(path) == PBMC, "Use the PBMC H5AD pinned in community-clustering/QUALIFICATION.json")
    with h5py.File(path, "r") as f:
        ids = [s.decode("utf-8") for s in f["obs"]["index"]]
        g = f["uns/neighbors/connectivities"]
        matrix = csr_matrix(tuple(g[k][:] for k in ("data", "indices", "indptr")),
                            shape=(len(ids), len(ids)))
    check(len(set(ids)) == len(ids) == 700, "Unexpected PBMC IDs")
    check((matrix != matrix.T).nnz == 0 and np.all(matrix.diagonal() == 0),
          "Expected symmetric PBMC connectivities with no loops")
    upper = triu(matrix, k=1, format="coo")
    edges = sorted(zip(upper.row.tolist(), upper.col.tolist(), map(float, upper.data), strict=True))
    check(len(edges) == 4996, "Unexpected PBMC edge count")
    return ids, edges


def graph_inputs(folder, ids, edges):
    check(all(0 <= i < j < len(ids) and w > 0 and math.isfinite(w) for i, j, w in edges),
          "Expected finite positive upper-triangle edges")
    graph = ig.Graph(n=len(ids), edges=[(i, j) for i, j, _ in edges],
                     edge_attrs={"weight": [w for _, _, w in edges]}, directed=False)
    check(graph.is_simple(), "Repeated edge")
    with (folder / "nodes.tsv").open("x", encoding="utf-8", newline="") as nodes:
        nodes.write("obs_id\n")
        nodes.writelines(cell + "\n" for cell in ids)
    with (folder / "graph.tsv").open("x", encoding="utf-8", newline="") as links:
        links.write("source\ttarget\tweight\n")
        links.writelines(f"{ids[i]}\t{ids[j]}\t{float(w)}\n" for i, j, w in edges)
    return graph


def labels(rows, ids):
    check([row["obs_id"] for row in rows] == ids, "Cell IDs or row order changed")
    result = [int(r["cluster"]) for r in rows]
    check(set(result) == set(range(len(set(result)))), "Expected consecutive labels starting at zero")
    return result


def partition(graph, objective, gamma, membership=None):
    return PARTITIONS[objective](graph, weights="weight", initial_membership=membership,
                                 resolution_parameter=gamma)


def objective_values(graph, objective, gamma, membership):
    # Compute the raw objective by community on the original simple undirected graph.
    weights = graph.es["weight"]
    mass = math.fsum(weights)
    inside = math.fsum(w for (i, j), w in zip(graph.get_edgelist(), weights, strict=True)
                       if membership[i] == membership[j])
    if objective == "rb":
        strengths = Counter()
        for label, degree in zip(membership, graph.strength(weights=weights), strict=True):
            strengths[label] += degree
        penalty = math.fsum(k * k for k in strengths.values()) / (2 * mass)
        offset = 0
    else:
        penalty = sum(n * (n - 1) for n in Counter(membership).values())
        offset = gamma * len(membership)
    raw = 2 * inside - gamma * penalty
    close(raw, partition(graph, objective, gamma, membership).quality(), "Independent quality")
    return raw, (raw - offset) / (2 * mass)


def overlap(left, right):
    # Label-invariant agreement without a dense pair matrix.
    def pairs(keys):
        return sum(n * (n - 1) // 2 for n in Counter(keys).values())

    total = len(left) * (len(left) - 1) // 2
    a, b, both = pairs(left), pairs(right), pairs(zip(left, right, strict=True))
    denominator = (a + b) * total - 2 * a * b
    ari = (2 * both * total - 2 * a * b) / denominator if denominator else 1.0
    return dict(pairs=total, disagreeing_pairs=a + b - 2 * both, adjusted_rand=ari)


def compare_step(graph, objective, gamma, native, reference, row, initial, expected):
    check(row["objective"] == objective and float(row["resolution"]) == gamma,
          "Wrong objective or resolution")
    iterations = int(row["iterations"])
    n = len(set(native))
    check(iterations == 2 and int(row["n_clusters"]) == n, "Wrong iteration or cluster count")
    for block in ig.VertexClustering(graph, membership=native):
        check(graph.induced_subgraph(block).is_connected(), "Disconnected native community")
    raw, norm = objective_values(graph, objective, gamma, native)
    start, _ = objective_values(graph, objective, gamma, initial)
    close(float(row["quality"]), raw, "Native raw quality")
    close(float(row["normalized_quality"]), norm, "Native normalized quality")
    check(raw + 2e-9 >= start, "Native quality decreased relative to the starting partition")
    ref_raw, ref_norm = objective_values(graph, objective, gamma, reference)
    agreement = overlap(native, reference)
    if expected is not None:
        check(overlap(native, expected)["disagreeing_pairs"] == 0, "Wrong analytical partition")
        check(agreement["disagreeing_pairs"] == 0, "Analytical graph differs from leidenalg")
    return dict(resolution=gamma, iterations=iterations, n_clusters=n, quality=raw,
                normalized_quality=norm, initial_quality=start, reference_clusters=len(set(reference)),
                reference_quality=ref_raw, reference_normalized_quality=ref_norm,
                normalized_quality_difference=norm - ref_norm,
                raw_quality_abs_error=abs(float(row["quality"]) - raw),
                normalized_quality_abs_error=abs(float(row["normalized_quality"]) - norm), **agreement)


def split(membership):
    counts = Counter(membership)
    ratio = counts[0] / counts[1] if counts[1] else None
    return counts, ratio, ratio is not None and ratio < CUTOFF


def run(folder, command, dataset, objective, seed, resolution=None, expected=None):
    folder.mkdir()
    ids, edges = dataset
    graph = graph_inputs(folder, ids, edges)
    sweep = resolution is None
    grid = GRID if sweep else (resolution,)
    args = (["--resolution-sweep", ",".join(map(str, grid)), "--split-ratio", str(CUTOFF)]
            if sweep else ["--resolution", str(resolution)])
    proc = subprocess.run([*command, "--nodes", "nodes.tsv", "--graph", "graph.tsv",
                           "--seed", str(seed), "--objective", objective, *args, "--out", "run"],
                          cwd=folder, capture_output=True, timeout=300)
    check(proc.returncode == 0, f"{folder.name} failed with {proc.returncode} {proc.stderr[-1200:]!r}")
    out = folder / "run"
    final = labels(read(out / "results.tsv", "obs_id cluster"), ids)
    qualities = read(out / "quality.tsv", "resolution objective quality normalized_quality n_clusters iterations")
    if sweep:
        trace = read(out / "sweep.tsv", "resolution n_clusters size_0 size_1 ratio qualified")
        members = read(out / "sweep-memberships.tsv", "resolution obs_id cluster")
        check(1 <= len(qualities) == len(trace) <= len(grid)
              and len(members) == len(ids) * len(trace), "Incomplete native sweep trace")
    else:
        check(len(qualities) == 1, "Expected one quality row")
    optimizer = la.Optimiser()
    optimizer.set_rng_seed(seed)
    previous = None
    initial = list(range(len(ids)))
    steps = []
    reference_stop = None
    reference_steps = []
    for i, gamma in enumerate(grid):
        # Retain the optimizer's random stream. Reuse each solver's own partition.
        # Continue the reference past its first split only when needed for a paired comparison.
        ref = partition(graph, objective, gamma, previous)
        optimizer.optimise_partition(ref, n_iterations=2)
        previous = ref.membership
        if reference_stop is None:
            counts, ratio, qualified = split(previous)
            reference_steps.append(dict(resolution=gamma, n_clusters=len(counts), size_0=counts[0],
                                        size_1=counts[1], ratio=ratio, quality=float(ref.quality())))
            if not sweep or qualified:
                reference_stop = gamma
        if i < len(qualities):
            native = final
            if sweep:
                rows = members[i * len(ids):(i + 1) * len(ids)]
                check(all(float(r["resolution"]) == gamma for r in rows), "Misordered sweep calls")
                native = labels(rows, ids)
                counts, ratio, qualified = split(native)
                summary = trace[i]
                check(float(summary["resolution"]) == gamma and int(summary["n_clusters"]) == len(counts)
                      and int(summary["size_0"]) == counts[0] and int(summary["size_1"]) == counts[1],
                      "Incorrect sweep counts")
                check((float(summary["ratio"]) if summary["ratio"] else None) == ratio
                      and int(summary["qualified"]) == int(qualified)
                      and qualified == (i + 1 == len(trace)), "Incorrect split-ratio or early stop")
            steps.append(compare_step(graph, objective, gamma, native, previous, qualities[i],
                                      initial, expected))
            initial = native
        if reference_stop is not None and i + 1 >= len(qualities):
            break
    check(initial == final, "Final assignments differ from the selected step")
    return dict(cells=len(ids), undirected_edges=len(edges), objective=objective, sweep=sweep,
                analytical=expected is not None, selected_resolution=steps[-1]["resolution"],
                reference_selected_resolution=reference_stop, reference_steps=reference_steps, steps=steps)


def validate(folder, command, public, seed):
    blocks = (list("ABCDEFG"), [(0, 1, 1), (0, 2, 1), (1, 2, 1), (2, 3, 0.5),
                                (3, 4, 1), (3, 5, 1), (4, 5, 1)])
    parts = [0, 0, 0, 1, 1, 1, 2]
    separate = (list("ABCDE"), [(0, 1, 1), (2, 3, 0.25)])
    cases = {}
    for name, dataset, objective, gamma, expected in [
        ("blocks-rb", blocks, "rb", 1.0, parts),
        ("blocks-cpm", blocks, "cpm", 0.5, parts),
        ("disconnected-rb", separate, "rb", 1.0, [0, 0, 1, 1, 2]),
        ("disconnected-cpm", separate, "cpm", 0.5, [0, 0, 1, 2, 3]),
        ("pbmc-rb", public, "rb", 1.0, None),
        ("pbmc-cpm", public, "cpm", 0.01, None),
        ("pbmc-sweep", public, "cpm", None, None),
    ]:
        cases[name] = run(folder / name, command, dataset, objective, seed, gamma, expected)
    close(cases["blocks-rb"]["steps"][0]["normalized_quality"], 11 / 26, "Block modularity")
    close(cases["blocks-cpm"]["steps"][0]["normalized_quality"], 5 / 26, "Block CPM")
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--pbmc", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    check(not args.out.exists(), "Choose a new output file")
    versions = {name: version(name) for name in ("leidenalg", "igraph", "numpy", "scipy", "h5py")}
    check(versions["leidenalg"] == "0.12.0" and versions["igraph"] == "1.0.0",
          "Use leidenalg 0.12.0 and igraph 1.0.0")
    jar = args.jar.resolve(strict=True)
    baseline, checker = digest(jar), digest(Path(__file__))
    command = [args.java, "-jar", str(jar), "cell-embed", "--method", "leiden", "--engine", "java"]
    with tempfile.TemporaryDirectory(prefix="native leiden ") as tmp:
        cases = validate(Path(tmp), command, pbmc(args.pbmc), args.seed)
    check((digest(jar), digest(Path(__file__)), digest(args.pbmc)) == (baseline, checker, PBMC),
          "An input changed during the check")
    steps = [s for case in cases.values() for s in case["steps"]]
    totals = dict(cases=len(cases), partitions=len(steps), communities=sum(s["n_clusters"] for s in steps),
                  membership_rows=sum(c["cells"] * len(c["steps"]) for c in cases.values()),
                  pairs=sum(s["pairs"] for s in steps),
                  disagreeing_pairs=sum(s["disagreeing_pairs"] for s in steps),
                  matching_partitions=sum(s["disagreeing_pairs"] == 0 for s in steps))
    report = dict(jar_sha256=baseline, checker_sha256=checker, pbmc_sha256=PBMC,
                  versions=versions, seed=args.seed, grid=GRID, split_ratio=CUTOFF, reference_iterations=2,
                  max_abs_error={q: max(s[q + "_abs_error"] for s in steps)
                                 for q in ("raw_quality", "normalized_quality")},
                  cases=cases, totals=totals)
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(totals, report["max_abs_error"])


if __name__ == "__main__":
    main()
