# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate full-family Scanpy rank_genes_groups controls without downloading data."""

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import json
from pathlib import Path
import platform
from zipfile import ZipFile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parents[3]
ARCHIVE = ROOT / "docs/literature/scanpy-workflow-checks/evidence.zip"
PBMC = Path(sc.__file__).resolve().parent / "datasets/10x_pbmc68k_reduced.zarr.zip"
VERSION = version("scanpy")
HEADER = ("group", "names", "scores", "logfoldchanges", "pvals", "pvals_adj",
          "pct_nz_group", "pct_nz_reference")


def checked(data, digest):
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Control SHA-256 mismatch, expected {digest}")
    return data


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8", newline="\n")


def table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def number(value):
    if not np.isfinite(value):
        raise ValueError(f"Nonfinite control value {value}")
    return format(float(value), ".17g")


def inputs(folder, x, cells, groups, genes):
    table(folder / "genes.tsv", ["gene"], ((g,) for g in genes))
    table(folder / "cells.tsv", ["cell", "group"], zip(cells, groups, strict=True))
    table(folder / "matrix.tsv", ["gene", *cells],
          ([g, *map(number, row)] for g, row in zip(genes, x.T, strict=True)))
    # Deliberately unsorted entries and one stored zero among implicit zeros.
    rows, cols = np.nonzero(x.T)
    zero_row, zero_col = np.argwhere(x.T == 0)[0]
    with (folder / "matrix.mtx").open("x", encoding="ascii", newline="\n") as f:
        print("%%MatrixMarket matrix coordinate real general", file=f)
        print(len(genes), len(cells), len(rows) + 1, file=f)
        print(zero_row + 1, zero_col + 1, 0, file=f)
        for i, j in zip(rows[::-1], cols[::-1], strict=True):
            print(i + 1, j + 1, number(x[j, i]), file=f)


def expected_rows(result, ref):
    for group in result["names"].dtype.names:
        for i, gene in enumerate(result["names"][group]):
            values = [result[k][group][i] for k in HEADER[2:6]]
            values.append(result["pts"].at[gene, group])
            values.append(result["pts_rest"].at[gene, group] if ref == "rest"
                          else result["pts"].at[gene, ref])
            yield [group, gene, *map(number, values)]


def generate(root, name, x, cells, groups, genes, *, target=None, ref="rest",
             ties=False, bonferroni=False, absolute=False, base=None, mean_log=True,
             archived=None):
    folder = root / name
    folder.mkdir()
    x = np.asarray(x, dtype=np.float64)
    obs = pd.DataFrame({"group": pd.Categorical(groups)}, index=cells)
    kwargs = {"dtype": np.float64} if VERSION == "1.9.1" else {}
    a = ad.AnnData(X=csr_matrix(x), obs=obs, var=pd.DataFrame(index=genes), **kwargs)
    if a.X.dtype != np.float64:
        raise ValueError("Expected double precision")
    a.uns["log1p"] = {"base": base}
    args = []
    if target is not None:
        args += ["--group", target]
    if ref != "rest":
        args += ["--reference", ref]
    if ties:
        args += ["--tie-correct", "true"]
    if bonferroni:
        args += ["--correction", "bonferroni"]
    if absolute:
        args += ["--rankby-abs", "true"]
    if base is not None:
        args += ["--log-base", str(base)]
    if not mean_log:
        args += ["--mean-in-log-space", "false"]
    options = {"mean_in_log_space": mean_log} if VERSION == "1.13.0" else {}
    sc.tl.rank_genes_groups(
        a, groupby="group", method="wilcoxon", use_raw=False, pts=True,
        groups="all" if target is None else [target], reference=ref,
        tie_correct=ties, rankby_abs=absolute, n_genes=None,
        corr_method="bonferroni" if bonferroni else "benjamini-hochberg", **options)
    result = a.uns["rank_genes_groups"]
    targets = {target} if target is not None else set(groups) - {ref}
    if set(result["names"].dtype.names) != targets or len(result["names"]) != len(genes):
        raise ValueError(f"Incomplete Scanpy output for {name}")
    inputs(folder, x, cells, groups, genes)
    write_json(folder / "args.json", args)
    table(folder / "expected.tsv", HEADER, expected_rows(result, ref))
    if archived is not None:
        (folder / "archived.tsv").write_bytes(archived)


def archived_case(out):
    with ZipFile(ARCHIVE) as z:
        data = checked(z.read("original/reference.h5ad"),
                       "d0f1c11132cd91bb38749d074b3c33fc717e265dbe43b872c8fc2190a392e719")
        markers = checked(z.read("capture/worker/outputs/markers-0000.tsv"),
                          "df108b37e5c9dd8b1e404e953da656b5e93c00fc72d9b9a74a39011038c9ba1c")
    # Read only the exact pre-scaling values and identities. Re-normalization
    # can split ties, and older AnnData versions cannot read all newer metadata.
    with h5py.File(BytesIO(data), "r") as f:
        raw = f["raw/X"]
        if raw.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("Expected CSR raw.X")
        x = csr_matrix(tuple(raw[k][:] for k in ("data", "indices", "indptr")),
                       shape=tuple(raw.attrs["shape"])).toarray()
        def strings(dataset):
            if isinstance(dataset, h5py.Group):
                if dataset.attrs["encoding-type"] != "nullable-string-array" or dataset["mask"][:].any():
                    raise ValueError("Missing or unrecognized identities")
                dataset = dataset["values"]
            return dataset.asstr()[:]
        cells = strings(f["obs"][f["obs"].attrs["_index"]]).tolist()
        genes = strings(f["raw/var"][f["raw/var"].attrs["_index"]]).tolist()
        codes = f["obs/group/codes"][:]
        if (codes < 0).any():
            raise ValueError("Missing cell group")
        groups = strings(f["obs/group/categories"])[codes].tolist()
    checked(x.T.astype("<f8").tobytes(),
            "0b94e0a9d0bc34105305f426287371e6606c89a35640b4b831af5267bf7ef8b8")
    generate(out, "archived", x, cells, groups, genes, ties=True, archived=markers)


def synthetic_cases(out):
    # The third group is included in the complement and excluded from the pair.
    groups = ["A"] * 6 + ["B"] * 5 + ["C"] * 4
    cells = [f"c{i}" for i in range(len(groups))]
    genes = ["up", "down", "absent", "uniform", "mixed", "rare", "third", "spread"]
    counts = np.array([
        [2, 5, 3, 1, 4, 4, 0, 0, 0, 1, 0, 9, 9, 8, 7],
        [0, 0, 0, 0, 0, 0, 7, 5, 4, 7, 6, 2, 0, 0, 1],
        [0] * 15, [3] * 15,
        [2, 2, 1, 0, 0, 0, 2, 1, 1, 0, 0, 1, 0, 1, 1],
        [0] * 10 + [1] + [0] * 4,
        [0] * 11 + [1, 2, 3, 4],
        [0, 0, 1, 0, 0, 99, 4, 4, 4, 4, 4, 1, 2, 3, 4],
    ], dtype=np.float64).T
    log = np.log1p(counts)
    generate(out, "named", log, cells, groups, genes, target="A", ref="B",
             bonferroni=True, absolute=True)
    generate(out, "subset", log, cells, groups, genes, target="B", ties=True)
    generate(out, "base2", np.log2(1 + counts), cells, groups, genes, base=2)
    if VERSION == "1.13.0":
        generate(out, "arithmetic", log, cells, groups, genes, target="A", mean_log=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    out = parser.parse_args().out
    if VERSION not in {"1.9.1", "1.10.4", "1.13.0"}:
        raise ValueError(f"Unsupported Scanpy version {VERSION}")
    sc.settings.n_jobs = 1
    out.mkdir(parents=True)
    sources = {ARCHIVE.name: sha256(ARCHIVE.read_bytes()).hexdigest()}
    if VERSION == "1.13.0":
        sc.settings.preset = "scanpy-v1"
        bundle = checked(PBMC.read_bytes(),
                         "1afd91a3e8edca5f7a5ecb9c6caed1a471b4046f51e6ad033677e42ffac11358")
        sources[PBMC.name] = sha256(bundle).hexdigest()
        pbmc = sc.datasets.pbmc68k_reduced()
        # Preserve the bundled raw log values exactly, widening them for both runs.
        generate(out, "pbmc", pbmc.raw.X.toarray(), pbmc.obs_names.tolist(),
                 pbmc.obs["bulk_labels"].tolist(), pbmc.raw.var_names.tolist(),
                 target="CD19+ B", ref="CD14+ Monocyte", ties=True)
    archived_case(out)
    synthetic_cases(out)
    packages = ["scanpy", "anndata", "h5py", "numpy", "pandas", "scipy", "statsmodels", "numba"]
    write_json(out / "meta.json", {
        "python": platform.python_version(),
        "versions": {p: version(p) for p in packages},
        "sources_sha256": sources,
        "files_sha256": {p.relative_to(out).as_posix(): sha256(p.read_bytes()).hexdigest()
                         for p in out.glob("*/*") if p.is_file()},
    })


if __name__ == "__main__":
    main()
