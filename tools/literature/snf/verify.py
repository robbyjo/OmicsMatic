#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java SNF and precomputed UMAP against P195, the cited R fork and umap-learn."""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys

for key in ("NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import openpyxl

CASES = {
    "published": [("boundary", "variance40", "boundaries.tsv")],
    "examples": [("one", "sqeuclidean", "one.tsv"), ("two", "sqeuclidean", "two.tsv")],
    "mixed": [("scores1", "sqeuclidean", "score1.tsv"), ("scores2", "sqeuclidean", "score2.tsv"),
              ("calls1", "jaccard", "call1.tsv"), ("calls2", "jaccard", "call2.tsv")],
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def check_source(a):
    metadata = json.loads((Path(__file__).resolve().parents[3]/"docs/literature/snf/RESULTS.json").read_text())
    for base, section in [(a.source, "article_files"), (a.snf, "reference_files")]:
        for k, entry in metadata[section].items():
            require(sha(base / k) == entry["sha256"], ("Source checksum mismatch", k))


def prepare(a):
    from xml.etree import ElementTree
    xml = ElementTree.parse(a.source / "P195.xml")
    paragraphs = [" ".join("".join(p.itertext()).split()) for p in xml.iter("p")]
    require("maxconway/SNFtool" in paragraphs[19] and "Jaccard" in paragraphs[20]
            and all(s in paragraphs[21] for s in ("K = 20", "0.3", "16", "concordanceNetworkNMI")), "P195 methods")
    roster = None
    for f in [2, 4, 5, 6]:
        book = openpyxl.load_workbook(a.source / f"mmc{f}.xlsx", read_only=True, data_only=True)
        try:
            sheet = list(book.active.values)
        finally:
            book.close()
        if f == 6:
            ids = list(sheet[0][1:])
            require(set(ids) == roster and len(ids) == 29 and len(sheet) == 14179, "Table S5")
            break
        names = {line[0] for line in sheet[1:]}
        require(len(sheet) == 30 and len(names) == 29 and (roster is None or names == roster), "Sample set")
        if f != 2:
            require(sheet[0][1] == "count", "Tables S3 and S4 are counts")
        roster = names
    positions = [r[0] for r in sheet[1:]]
    require(len(set(positions)) == len(positions), "Repeated position")
    values = np.array([r[1:] for r in sheet[1:]], dtype=np.float64).T
    require(np.all(np.isfinite(values)), "Review unresolved values before filtering")
    with (a.out / "boundaries.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["obs_id", *positions])
        for name, row in zip(ids, values):
            writer.writerow([name, *row])
    subprocess.run([a.rscript, "--vanilla", Path(__file__).with_name("reference.R").resolve(),
                    a.snf.resolve(), a.out.resolve()], cwd=a.out, timeout=240, check=True)
    for case, layers in CASES.items():
        content = "view\tmetric\tmatrix\n" + "".join("\t".join(l) + "\n" for l in layers)
        (a.out / (case+".tsv")).write_text(content)
    return {"samples": len(ids), "positions": len(positions), "missing": 0,
            "retained": len((a.out / "retained.txt").read_text().splitlines())}


def run(a, *args):
    process = subprocess.run([a.java, "-jar", str(a.jar.resolve()), "cell-embed", *args, "--no-log", "--no-config"],
                             cwd=a.out, timeout=240, capture_output=True)
    require(process.returncode == 0, (args, process.returncode, process.stderr[-900:]))


def compare_matrix(path, labels, reference, *, atol=2e-11):
    table = read(path)
    require(table[0][1:] == labels and [r[0] for r in table[1:]] == labels, path)
    matrix = np.asarray([r[1:] for r in table[1:]], dtype=float)
    require(np.isfinite(matrix).all() and np.array_equal(matrix, matrix.T), path)
    error = float(np.abs(matrix-reference).max())
    require(np.allclose(matrix, reference, rtol=2e-10, atol=atol), (path, error))
    return error


def compare(a, case, layers):
    folder = a.out / ("fit-" + case)
    original = a.out / case
    ids = [r[0] for r in read(a.out / layers[0][-1])[1:]]
    single = len(layers) == 1
    run(a, "--method", "snf-view" if single else "snf", "--views", case+".tsv", "--out", str(folder.resolve()))
    results = {"samples": len(ids), "layers": len(layers)}
    for i, (key, _, _) in enumerate(layers, 1):
        prefix = f"view-{i:02d}-"
        reference = np.loadtxt(original / f"{i}-d.tsv")
        # dist2 uses a Gram matrix. Subtracting large, nearly equal terms leaves
        # roundoff even on the diagonal of the 5,672-column comparison.
        if single:
            results["reference_self_distance_max"] = float(np.max(np.abs(np.diag(reference))))
        results[key+"_distance_error"] = compare_matrix(
            folder / (("" if single else prefix) + "distances.tsv"), ids, reference, atol=5e-10 if single else 2e-11)
        results[key+"_affinity_error"] = compare_matrix(folder / (prefix+"affinity.tsv"), ids,
                                                        np.loadtxt(original / f"{i}-a.tsv"))
    if single:
        require([r[0] for r in read(folder/"view-01-features.tsv")[1:]] ==
                (a.out/"retained.txt").read_text().splitlines(), "Feature ranks")
    else:
        fused = np.loadtxt(original / "fusion.tsv")
        results["fusion_error"] = compare_matrix(folder/"fusion.tsv", ids, fused)
        results["literal_error"] = compare_matrix(folder/"half-minus-similarity.tsv", ids, .5-fused)
        results["negative_self_distances"] = int((np.diag(fused) > .5).sum())
        distance = .5-fused
        np.fill_diagonal(distance, 0)
        results["distance_error"] = compare_matrix(folder/"distances.tsv", ids, distance)
        views = [v[0] for v in layers]+["fused"]
        nmi = np.loadtxt(original/"nmi.tsv")
        results["nmi_error"] = compare_matrix(folder/"concordance.tsv", views, nmi)
        results["view_distance_error"] = compare_matrix(folder/"view-distances.tsv", views, 1-nmi)
    labels = np.loadtxt(original/"labels.tsv", ndmin=2)
    observed = np.asarray([r[1:] for r in read(folder/"partitions.tsv")[1:]], dtype=int)
    require([r[0] for r in read(folder/"partitions.tsv")[1:]] == ids, "Partition order")
    require(labels.shape == observed.shape, "Partition shape")
    for x, y in zip(observed.T, labels.T):
        require(np.array_equal(x[:, None] == x, y[:, None] == y), ("Partition differs", case))
    results["matching_partitions"] = int(labels.shape[1])
    return results


def compare_umap(a, case):
    from umap import UMAP
    from sklearn.metrics import pairwise_distances
    file = a.out / ("fit-"+case) / "distances.tsv"
    rows = read(file)
    ids = rows[0][1:]
    matrix = np.asarray([r[1:] for r in rows[1:]], dtype=np.float32)
    require(np.all(matrix >= 0) and np.all(np.diag(matrix) == 0), "Distance convention")
    ref = UMAP(n_components=2, n_neighbors=8, init="random", n_epochs=200, metric="precomputed",
               random_state=42, n_jobs=1).fit(matrix)
    options = ["--method", "umap", "--engine", "java", "--metric", "precomputed", "--matrix", str(file.resolve()),
               "--components", "2", "--neighbors", "8", "--epochs", "200", "--init", "random", "--seed", "42"]
    dest = a.out / ("map-"+case)
    repeat = a.out / ("repeat-"+case)
    for directory in [dest, repeat]:
        run(a, *options, "--out", str(directory.resolve()))
    for f in ["graph.tsv", "results.tsv", "bandwidths.tsv"]:
        require(sha(dest / f) == sha(repeat / f), "Repeat "+f)
    w = ref.graph_.toarray()
    graph = np.zeros_like(w)
    ix = {label: i for i, label in enumerate(ids)}
    for left, right, weight in read(dest/"graph.tsv")[1:]:
        i, j = ix[left], ix[right]
        require(i != j and graph[i, j] == 0, "Repeated edge")
        graph[i, j] = graph[j, i] = float(weight)
    same = np.array_equal(w > 0, graph > 0)
    error = float(np.abs(w-graph).max())
    require(same and error <= 1e-6, ("Different graph", case, error, int(((w>0)!=(graph>0)).sum())))
    result = read(dest / "results.tsv")[1:]
    require([r[0] for r in result] == ids, "Output order")
    coords = np.array([r[1:] for r in result], dtype=float)
    require(coords.shape == (len(ids), 2) and np.isfinite(coords).all(), "Coordinates")

    def neighbors(x):
        d = pairwise_distances(x.astype(float))
        np.fill_diagonal(d, np.inf)
        return np.argsort(d, axis=1, kind="stable")[:, :7]

    common = sum(len(set(x) & set(y)) for x, y in zip(neighbors(coords), neighbors(ref.embedding_)))
    return {"edges": int(np.count_nonzero(graph)//2), "max_weight_error": error, "same_edges": bool(same),
            "common_neighbors_at_7": common, "neighbor_slots": len(ids)*7, "exact_java_replay": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="P195.xml, mmc2.xlsx, mmc4.xlsx, mmc5.xlsx, mmc6.xlsx")
    parser.add_argument("--snf", type=Path, required=True, help="Verified source directory of maxconway/SNFtool")
    parser.add_argument("--out", type=Path, required=True, help="New private output directory")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    a = parser.parse_args()
    require(version("umap-learn") == "0.5.3", "Use umap-learn 0.5.3 for this comparison")
    check_source(a)
    a.out.mkdir()
    results = {"boundary_source": prepare(a), "umap_version": version("umap-learn")}
    require(results["boundary_source"]["retained"] == 5672, "Retained feature count")
    results["R_and_plyr"] = (a.out/"R-version.txt").read_text().splitlines()
    for case, layers in CASES.items():
        results[case] = compare(a, case, layers)
        results[case]["umap"] = compare_umap(a, case)
        print(case, results[case], flush=True)
    (a.out/"checked.json").write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as error:
        print("SKIP3. Restore missing sources or programs.", error, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError, KeyError, IndexError) as error:
        print("FAIL2. Check inputs, comparison versions and the reported difference.", error, file=sys.stderr)
        sys.exit(2)
