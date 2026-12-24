#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native scores, loadings, masks, selection and variance against Scanpy."""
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
ROOT = Path(__file__).resolve().parents[3]
ARCHIVE = ROOT / "docs/literature/scanpy-workflow-checks/evidence.zip"
PBMC = Path(sc.__file__).resolve().parent / "datasets/10x_pbmc68k_reduced.zarr.zip"
ORIGINAL = "d0f1c11132cd91bb38749d074b3c33fc717e265dbe43b872c8fc2190a392e719"
PBMC_HASH = "1afd91a3e8edca5f7a5ecb9c6caed1a471b4046f51e6ad033677e42ffac11358"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read(path, columns):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        require(next(reader) == columns, f"Unexpected {path.name} columns")
        return list(reader)


def matrix(path, id_name, labels, components):
    rows = read(path, [id_name, *components])
    require([r[0] for r in rows] == labels, f"Changed {id_name} order")
    return np.array([r[1:] for r in rows], dtype=np.float64)


def numeric(name, actual, reference, absolute, relative=1e-7):
    require(actual.shape == reference.shape, f"{name} shape")
    require(np.isfinite(actual).all() and np.isfinite(reference).all(), f"Nonfinite {name}")
    np.testing.assert_allclose(actual, reference, atol=absolute, rtol=relative, err_msg=name)
    return float(np.max(np.abs(actual-reference)))


def original():
    with ZipFile(ARCHIVE) as archive:
        data = archive.read("original/reference.h5ad")
    require(sha256(data).hexdigest() == ORIGINAL, "Unexpected archived H5AD")
    with h5py.File(BytesIO(data), "r") as f:
        def labels(axis):
            field = f[axis][f[axis].attrs["_index"]]
            if isinstance(field, h5py.Group):
                require(field.attrs["encoding-type"] == "nullable-string-array"
                        and not field["mask"][:].any(), "Missing or unrecognized IDs")
                field = field["values"]
            return field.asstr()[:].tolist()
        ref = tuple(f[name][:] for name in ("obsm/X_pca", "varm/PCs", "uns/pca/variance",
                                            "uns/pca/variance_ratio"))
        return f["X"][:], labels("obs"), labels("var"), f["var/highly_variable"][:], ref


def upstream(x, flags, k, dtype, sparse):
    values = csr_matrix(x) if sparse else x.copy()
    obj = ad.AnnData(values, dtype=x.dtype) if EDITION == "1.9.1" else ad.AnnData(values)
    mask = None
    if flags is not None:
        obj.var["highly_variable"] = flags
        mask = "var.highly_variable"
    if EDITION == "1.13.0":
        sc.pp.pca(obj, n_comps=k, mask=mask, dtype=dtype, rng=7, svd_solver="arpack")
    elif EDITION == "1.10.4":
        sc.pp.pca(obj, n_comps=k, mask_var="highly_variable" if flags is not None else None,
                  dtype=dtype, random_state=7, svd_solver="arpack")
    else:
        sc.pp.pca(obj, n_comps=k, use_highly_variable=flags is not None, dtype=dtype,
                  random_state=7, svd_solver="arpack")
    return (obj.obsm["X_pca"], obj.varm["PCs"], obj.uns["pca"]["variance"],
            obj.uns["pca"]["variance_ratio"])


def inputs(folder, x, cells, genes, flags, encoding):
    table(folder/"cells.tsv", ["cell"], ((c,) for c in cells))
    args = ["--cells", "cells.tsv"]
    if encoding == "mtx":
        table(folder/"genes.tsv", ["gene"], ((g,) for g in genes))
        i, j = np.nonzero(x)
        with (folder/"matrix.mtx").open("x", encoding="ascii", newline="\n") as f:
            print("%%MatrixMarket matrix coordinate real general", file=f)
            print(len(genes), len(cells), len(i), file=f)
            for c, g in zip(i[::-1], j[::-1]):
                print(g+1, c+1, format(x[c, g], ".17g"), file=f)
        args.extend(["--matrix", "matrix.mtx", "--genes", "genes.tsv"])
    else:
        table(folder/"matrix.tsv", ["gene", *reversed(cells)],
              ([g, *(format(v, ".17g") for v in x[::-1, j])] for j, g in enumerate(genes)))
        args.extend(["--matrix", "matrix.tsv"])
    if flags is not None:
        args.extend(["--mask", "mask.tsv"])
        rows = list(zip(genes, flags))[::-1]
        if encoding == "mtx":
            table(folder/"mask.tsv", ["gene"], ((g,) for g, use in rows if use))
        else:
            table(folder/"mask.tsv", ["gene", "highly_variable"], rows)
            args.extend(["--mask-column", "highly_variable"])
    return args


def compare(parent, command, name, x, cells, genes, flags, k, encoding, solver, dtype,
            ref=None, exclude=(), target=None):
    work = parent/name
    work.mkdir()
    opts = inputs(work, x, cells, genes, flags, encoding)
    if k is not None:
        opts.extend(["--components", str(k)])
    if target is not None:
        opts.extend(["--variance-target", str(target)])
    if exclude:
        opts.extend(["--exclude-pcs", ",".join(map(str, exclude))])
    cached = ref is not None
    if ref is None:
        ref = upstream(x, flags, k, dtype, encoding == "mtx")
    scores, loadings, variance, ratio = ref
    orientation = "sample" if not cached and EDITION == "1.9.1" else "feature"
    proc = subprocess.run([*command, *opts, "--orientation", orientation, "--solver", solver, "--dtype", dtype,
                           "--out", "native"],
                          cwd=work, capture_output=True, timeout=300)
    require(proc.returncode == 0, f"{name} exit {proc.returncode} {proc.stderr[-1200:]!r}")
    results = work/"native/results"
    components = [f"PC{i+1}" for i in range(len(variance))]
    mask = np.ones(len(genes), dtype=bool) if flags is None else flags
    actual_mask = read(results/"gene-mask.tsv", ["gene", "selected"])
    require(actual_mask == [[g, str(bool(b)).lower()] for g, b in zip(genes, mask)], "Gene mask")
    u = matrix(results/"scores.tsv", "cell", cells, components)
    v = matrix(results/"loadings.tsv", "gene", genes, components)
    require(np.count_nonzero(v[~mask]) == 0, "Excluded gene loadings")
    fields = ["component", "variance", "variance_ratio", "cumulative_ratio", "retained"]
    rows = read(results/"variance.tsv", fields)
    require([r[0] for r in rows] == components, "PC labels")
    actual = np.array([r[1:4] for r in rows], dtype=float)
    prefix = len(variance) if target is None else 1 + int(np.searchsorted(np.cumsum(ratio), target))
    take = [i < prefix and i+1 not in exclude for i in range(len(variance))]
    require([r[4] for r in rows] == [str(b).lower() for b in take], "Retained axes")
    kept = [pc for pc, b in zip(components, take) if b]
    subset = matrix(results/"selected-scores.tsv", "cell", cells, kept)
    require(np.array_equal(u[:, take], subset), "Subset scores changed")
    if dtype == "float32":
        require(np.array_equal(u, u.astype("float32")), "Score precision")
    # Compare signed axes as returned. No sign alignment or subspace rotation.
    err = dict(scores=numeric(name, u, scores, 2e-6 if dtype == "float32" else 1e-6),
               loadings=numeric(name, v, loadings, 2e-7),
               variance=numeric(name, actual[:, 0], variance, 2e-9),
               ratio=numeric(name, actual[:, 1], ratio, 2e-10),
               cumulative=numeric(name, actual[:, 2], np.cumsum(ratio), 2e-10))
    return dict(source="original/reference.h5ad" if cached else "scanpy.pp.pca",
                encoding=encoding, orientation=orientation, solver=solver, dtype=dtype, cells=len(cells), genes=len(genes),
                features=int(mask.sum()), components=len(components), retained=kept,
                scores=int(u.size), loadings=int(v.size), excluded_zeros=int(v[~mask].size),
                max_abs_error=err)


def validate(folder, command):
    x, cells, genes, mask, ref = original()
    require(x.shape == (60, 80) and mask.sum() == 40 and len(ref[2]) == 10, "Archive shape")
    cases = {}
    for ext, solver in (("tsv", "dense"), ("mtx", "sparse")):
        name = "archived-" + ext
        cases[name] = compare(folder, command, name, x, cells, genes, mask, 10, ext, solver,
                              "float64", ref=ref, exclude=(1,))
    rng = np.random.default_rng(20261224)
    for name, n, p, k, ext in (("wide", 30, 90, None, "tsv"), ("tall", 220, 47, 20, "mtx"),
                              ("sparse", 460, 580, 12, "mtx")):
        x = rng.normal(size=(n, p))
        x[rng.random(x.shape) < .83] = 0
        x[:, 0] += 45*x[:, 1]
        cells = [f"c{i}" for i in range(n)]
        genes = [f"g{i}" for i in range(p)]
        flags = None if name == "wide" else np.arange(p) % 4 != 3
        cases[name] = compare(folder, command, name, x, cells, genes, flags, k, ext,
                              "sparse" if name == "sparse" else "auto", "float64", target=.5)
    if EDITION != "1.13.0":
        return cases
    require(digest(PBMC) == PBMC_HASH, "Unexpected bundled PBMC data")
    data = sc.datasets.pbmc68k_reduced()
    require(data.shape == (700, 765), "PBMC shape")
    # Preserve the packaged feature order and values, choosing a deterministic subset
    # so the zero-filled rows and the variance denominator can both be checked.
    flags = np.arange(data.n_vars) % 5 != 1
    cases["pbmc"] = compare(folder, command, "pbmc", data.X.astype("float64"),
                            list(data.obs_names), list(data.var_names), flags, None,
                            "tsv", "auto", "float32", exclude=(1, 3))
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
    versions = {k: version(k) for k in ("scanpy", "numpy", "anndata", "scikit-learn", "scipy", "h5py")}
    tested = {"1.9.1": "1.3.2", "1.10.4": "1.6.1", "1.13.0": "1.10.0"}
    require(tested.get(EDITION) == versions["scikit-learn"], "Use a tested Scanpy and scikit-learn pair")
    with tempfile.TemporaryDirectory(prefix="native PCA ") as tmp:
        cases = validate(Path(tmp), [args.java, "-jar", jar, "scanpy-tools", "pca"])
    require(digest(jar) == baseline, "JAR changed during comparison")
    totals = {k: sum(r[k] for r in cases.values()) for k in
              ("scores", "loadings", "components", "excluded_zeros")}
    report = dict(jar_sha256=baseline, cases=cases, totals=totals, versions=versions,
                  h5ad_sha256=ORIGINAL, pbmc_sha256=PBMC_HASH if 'pbmc' in cases else None, checker_sha256=digest(Path(__file__)))
    with args.out.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")
    print(totals)


if __name__ == "__main__":
    main()
