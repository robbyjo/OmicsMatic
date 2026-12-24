#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare ranked distances and sparse connectivity graphs with Scanpy pp.neighbors."""
import argparse
import csv
from hashlib import file_digest, sha256
from importlib.metadata import version
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import anndata as ad
import h5py
import numpy as np
import scanpy as sc
from scipy.sparse import csr_matrix

EDITION = version("scanpy")
TESTED = {"1.13.0": ("1.10.0", "0.6.1"), "1.10.4": ("1.6.1", "0.5.12"),
          "1.9.1": ("1.3.2", "0.5.7")}
ROOT = Path(__file__).resolve().parents[3]
ARCHIVE = ROOT / "docs/literature/scanpy-workflow-checks/evidence.zip"
ORIGINAL = "d0f1c11132cd91bb38749d074b3c33fc717e265dbe43b872c8fc2190a392e719"
PBMC = Path(sc.__file__).resolve().parent / "datasets/10x_pbmc68k_reduced.zarr.zip"
PBMC_HASH = "1afd91a3e8edca5f7a5ecb9c6caed1a471b4046f51e6ad033677e42ffac11358"
GRAPHS = ("distances", "connectivities")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def original():
    with ZipFile(ARCHIVE) as archive:
        data = archive.read("original/reference.h5ad")
    require(sha256(data).hexdigest() == ORIGINAL, "Unexpected archived H5AD")
    with h5py.File(BytesIO(data), "r") as f:
        field = f["obs"][f["obs"].attrs["_index"]]
        if isinstance(field, h5py.Group):
            require(field.attrs["encoding-type"] == "nullable-string-array"
                    and not field["mask"][:].any(), "Missing or unrecognized cell IDs")
            field = field["values"]
        x = f["obsm/X_pca"][:]
        require(x.shape == (60, 10) and f["uns/neighbors/params/n_neighbors"][()] == 10,
                "Unexpected archived PCA or neighbor count")
        graphs = {}
        for name in GRAPHS:
            g = f["obsp"][name]
            require(g.attrs["encoding-type"] == "csr_matrix", f"Expected CSR {name}")
            graphs[name] = csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                                      shape=tuple(g.attrs["shape"]))
        return x, field.asstr()[:].tolist(), graphs


def upstream(x, k, metric, method):
    # X already contains just the requested axes. Avoid automatic PCA or reselection.
    obj = ad.AnnData(x, dtype=x.dtype) if EDITION == "1.9.1" else ad.AnnData(x)
    kwargs = dict(use="X", rng=7) if EDITION == "1.13.0" else dict(use_rep="X", random_state=7)
    sc.pp.neighbors(obj, n_neighbors=k, method=method, metric=metric, **kwargs)
    return {name: obj.obsp[name] for name in GRAPHS}


def expected(graph, cells, k, name):
    require(graph.shape == (len(cells), len(cells)), f"{name} shape mismatch")
    coo = graph.tocoo()
    require(np.isfinite(coo.data).all() and (coo.data > 0).all(), f"Invalid reference {name}")
    edges = {(cells[i], cells[j]): float(v) for i, j, v in zip(coo.row, coo.col, coo.data)}
    require(len(edges) == coo.nnz and (coo.row != coo.col).all(), f"Repeated or self edge in {name}")
    ranks = {}
    if name == "distances":
        # CSR entries may be sorted by cell index, especially in Scanpy 1.9.1.
        rows = {cell: [] for cell in cells}
        for (i, j), value in edges.items():
            rows[i].append((value, j))
        for i, row in rows.items():
            require(len(row) == k-1 and len({d for d, _ in row}) == k-1,
                    f"Expected {k-1} distinct distances for {i}")
            for rank, (_, j) in enumerate(sorted(row), 1):
                ranks[i, j] = rank
    return edges, ranks


def compare_edges(path, case, graph, cells, k, tolerance):
    name = path.stem
    edges, ranks = expected(graph, cells, k, name)
    fields = ["cell", "neighbor", "rank", "distance"] if ranks else ["cell", "neighbor", "connectivity"]
    count = len(edges)
    maximum = 0.0
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        require(next(reader) == fields, f"{case} unexpected {name} header")
        for row in reader:
            require(len(row) == len(fields), f"{case} malformed {name} row")
            pair = tuple(row[:2])
            require(pair in edges, f"{case} repeated or unexpected {name} edge {pair}")
            if ranks:
                require(int(row[2]) == ranks[pair], f"{case} wrong rank for {pair}")
            target = edges.pop(pair)
            actual = float(row[-1])
            error = abs(actual - target)
            require(actual > 0 and error <= tolerance,
                    f"{case} {name} {pair} received {actual}, expected {target} within {tolerance}")
            maximum = max(maximum, error)
    if edges:
        raise ValueError(f"{case} missing {len(edges)} {name} edges, including {next(iter(edges))}")
    return count, maximum


def compare(parent, command, name, x, cells, k=15, metric="euclidean", method="umap",
            n_pcs=None, ref=None):
    work = parent / name
    work.mkdir()
    x = np.asarray(x, dtype=np.float64)
    require(len(set(cells)) == len(cells) == len(x) and np.isfinite(x).all(), f"{name} input")
    with (work / "matrix.tsv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell", *(f"axis-{j+1}" for j in range(x.shape[1]))])
        for cell, row in zip(cells, x):
            writer.writerow([cell, *(format(v, ".17g") for v in row)])
    opts = ["--matrix", "matrix.tsv", "--out", "native"]
    if k != 15:
        opts.extend(["--n-neighbors", str(k)])
    if n_pcs is not None:
        opts.extend(["--n-pcs", str(n_pcs)])
    if metric != "euclidean":
        opts.extend(["--metric", metric])
    solver = None
    if method != "umap":
        opts.extend(["--method", method])
    else:
        solver = "newton" if EDITION == "1.13.0" else "bisection"
        if solver == "bisection":
            opts.extend(["--solver", solver])
    cached = ref is not None
    if not cached:
        ref = upstream(x[:, :n_pcs].copy(), k, metric, method)
    proc = subprocess.run([*command, *opts], cwd=work, capture_output=True, timeout=300)
    require(proc.returncode == 0, f"{name} exit {proc.returncode} {proc.stderr[-1200:]!r}")
    tolerances = dict(distances=2e-11, connectivities=3e-5 if method == "umap" else 2e-11)
    counts, errors = {}, {}
    for key in GRAPHS:
        path = work / "native/results" / f"{key}.tsv"
        counts[key], errors[key] = compare_edges(path, name, ref[key], cells, k, tolerances[key])
    return dict(source="original/reference.h5ad" if cached else "scanpy.pp.neighbors",
                umap_version="0.6.0" if cached else version("umap-learn"),
                cells=len(cells), dimensions=x.shape[1], n_pcs=n_pcs or x.shape[1],
                n_neighbors=k, metric=metric, method=method, solver=solver,
                absolute_tolerance=tolerances, max_abs_error=errors, **counts)


def validate(folder, command):
    cases = {}
    rng = np.random.default_rng(20261224)
    x = rng.normal(size=(47, 12))
    cells = [f"cell-{i}" for i in range(len(x))]
    panels = [
        ("defaults", 15, "euclidean", "umap", None),
        ("single-neighbor", 2, "euclidean", "umap", None),
        ("cosine-prefix", 10, "cosine", "umap", 7),
        ("manhattan", 8, "manhattan", "umap", None),
        ("gauss-even", 7, "euclidean", "gauss", 5),
        ("gauss-odd", 8, "manhattan", "gauss", None),
    ]
    if EDITION == "1.13.0":
        panels.append(("jaccard", 9, "cosine", "jaccard", None))
    for name, k, metric, method, axes in panels:
        cases[name] = compare(folder, command, name, x, cells, k, metric, method, axes)
    if EDITION == "1.13.0":
        x, cells, ref = original()
        cases["archived"] = compare(folder, command, "archived", x, cells, 10, ref=ref)
        require(digest(PBMC) == PBMC_HASH, "Unexpected bundled PBMC data")
        data = sc.datasets.pbmc68k_reduced()
        require(data.shape == (700, 765), "PBMC shape")
        for metric, k in (("cosine", 30), ("euclidean", 15)):
            name = "pbmc-" + metric
            cases[name] = compare(folder, command, name, data.obsm["X_pca"],
                                  list(data.obs_names), k, metric)
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report file")
    jar = args.jar.resolve(strict=True)
    baseline = digest(jar)
    checker = digest(Path(__file__))
    versions = {k: version(k) for k in ("scanpy", "numpy", "anndata", "scikit-learn",
                                        "scipy", "h5py", "umap-learn", "numba")}
    require(TESTED.get(EDITION) == (versions["scikit-learn"], versions["umap-learn"]),
            "Use a tested combination of Scanpy, scikit-learn and umap-learn")
    sc.settings.n_jobs = 1
    with tempfile.TemporaryDirectory(prefix="native neighbors ") as tmp:
        cases = validate(Path(tmp), [args.java, "-jar", jar, "scanpy-tools", "neighbors"])
    require(digest(jar) == baseline and checker == digest(Path(__file__)),
            "JAR or checker changed during comparison")
    totals = {k: sum(r[k] for r in cases.values()) for k in GRAPHS}
    errors = {k: max(r["max_abs_error"][k] for r in cases.values()) for k in GRAPHS}
    report = dict(jar_sha256=baseline, checker_sha256=checker, cases=cases, totals=totals,
                  versions=versions, max_abs_error=errors,
                  h5ad_sha256=ORIGINAL if "archived" in cases else None,
                  pbmc_sha256=PBMC_HASH if "pbmc-cosine" in cases else None)
    with args.out.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")
    print(totals, errors)


if __name__ == "__main__":
    main()
