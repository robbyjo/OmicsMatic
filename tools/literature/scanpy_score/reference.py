# SPDX-License-Identifier: GPL-3.0-or-later
"""Produce offline Scanpy gene score, control membership and cell-cycle comparisons."""

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
from io import BytesIO
import json
from pathlib import Path
import platform
import sys
from zipfile import ZipFile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parents[3]
ARCHIVE = ROOT / "docs/literature/scanpy-workflow-checks/evidence.zip"
PROTOCOL = ROOT / "examples/scanpy-workflow/protocol.json"
PBMC = Path(sc.__file__).resolve().parent / "datasets/10x_pbmc68k_reduced.zarr.zip"
VERSION = version("scanpy")


def checked(data, digest):
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Expected SHA-256 {digest}")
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
        raise ValueError(f"Nonfinite value {value}")
    return format(float(value), ".17g")


def inputs(folder, x, cells, genes, sets, pool):
    table(folder / "genes.tsv", ["gene"], ((g,) for g in genes))
    # These labels only exercise grouped summaries. They have no study meaning.
    table(folder / "cells.tsv", ["cell", "donor"],
          ((cell, f"synthetic-{i % 3}") for i, cell in enumerate(cells)))
    table(folder / "sets.tsv", ["set", "gene"],
          ((name, gene) for name, members in sets.items() for gene in members))
    if pool is not None:
        table(folder / "pool.tsv", ["gene"], ((gene,) for gene in pool))
    table(folder / "matrix.tsv", ["gene", *cells],
          ([g, *map(number, row)] for g, row in zip(genes, x.T, strict=True)))
    # Unsorted coordinates, one explicit zero and all other zeros implicit.
    rows, cols = np.nonzero(x.T)
    zr, zc = np.argwhere(x.T == 0)[0]
    with (folder / "matrix.mtx").open("x", encoding="ascii", newline="\n") as f:
        print("%%MatrixMarket matrix coordinate real general", file=f)
        print(len(genes), len(cells), len(rows) + 1, file=f)
        print(zr + 1, zc + 1, 0, file=f)
        for i, j in zip(rows[::-1], cols[::-1], strict=True):
            print(i + 1, j + 1, number(x[j, i]), file=f)


def upstream(a, sets, options, cycle):
    # Scanpy does not return selected controls. Observe the unmodified function
    # at return, including both nested calls in score_genes_cell_cycle.
    captured = []

    def observe(frame, event, result):
        if (event == "return" and frame.f_code.co_name == "score_genes"
                and frame.f_globals.get("__name__") == "scanpy.tools._score_genes"
                and "control_genes" in frame.f_locals):
            captured.append(sorted(frame.f_locals["control_genes"]))

    previous = sys.getprofile()
    sys.setprofile(observe)
    try:
        if cycle:
            sc.tl.score_genes_cell_cycle(a, s_genes=sets["S"], g2m_genes=sets["G2M"], **options)
            scores = {k: a.obs[k + "_score"].to_numpy(copy=True) for k in sets}
        else:
            scores = {}
            for name, genes in sets.items():
                sc.tl.score_genes(a, gene_list=genes, **options)
                scores[name] = a.obs["score"].to_numpy(copy=True)
    finally:
        sys.setprofile(previous)
    controls = dict(zip(sets, captured, strict=True))
    for name, genes in controls.items():
        if not genes or len(set(genes)) != len(genes) or set(genes).intersection(sets[name]):
            raise ValueError(f"Invalid upstream control membership for {name}")
    return scores, controls


def generate(root, name, x, cells, genes, sets, *, bins=4, size=4, ref=True,
             pool=None, seed=None, generator=False, cycle=False, archived=None):
    folder = root / name
    folder.mkdir()
    x = np.asarray(x, dtype=np.float64)
    kwargs = {"dtype": np.float64} if VERSION == "1.9.1" else {}
    a = ad.AnnData(X=csr_matrix(x), obs=pd.DataFrame(index=cells),
                   var=pd.DataFrame(index=genes), **kwargs)
    if a.X.dtype != np.float64:
        raise ValueError("Expected double precision")
    options = dict(n_bins=bins, gene_pool=pool)
    args = ["--version", VERSION, "--ctrl-as-ref", str(ref).lower(), "--n-bins", str(bins)]
    if VERSION != "1.9.1":
        options["ctrl_as_ref"] = ref
    elif not ref:
        raise ValueError("Scanpy 1.9.1 excludes targets after sampling only")
    if cycle:
        args += ["--cell-cycle", "true"]
    else:
        options["ctrl_size"] = size
        args += ["--ctrl-size", str(size)]
    if seed is not None:
        options["rng" if generator else "random_state"] = seed
        args += ["--seed", str(seed), "--rng", "generator" if generator else "legacy"]
    scores, controls = upstream(a, sets, options, cycle)
    if archived is not None:
        np.testing.assert_allclose(scores["signature"], archived, rtol=0, atol=1e-12)
    inputs(folder, x, cells, genes, sets, pool)
    write_json(folder / "args.json", args)
    table(folder / "expected.tsv", ["set", "cell", "score"],
          ((key, c, number(s)) for key in sets for c, s in zip(cells, scores[key], strict=True)))
    table(folder / "controls.tsv", ["set", "gene"],
          ((key, g) for key in sets for g in controls[key]))
    if cycle:
        phases = a.obs["phase"].tolist()
        if set(phases) != {"S", "G2M", "G1"}:
            raise ValueError("Expected all three cell-cycle phases")
        table(folder / "phases.tsv", ["cell", "phase"], zip(cells, phases, strict=True))


def synthetic_cases(out):
    cells = [f"cell-{i}" for i in range(8)]
    genes = [f"g{i:02}" for i in range(36)]
    # Three blocks of tied gene means. The last cell is zero in both signatures.
    x = np.zeros((len(cells), len(genes)))
    for j in range(len(genes)):
        level, pos = divmod(j, 12)
        if pos < 2:
            x[pos, j] = 12
        else:
            x[2, j] = 2
            x[3 + pos % 4, j] = 10
        x[6, j] += 4 * level
    sets = {"first": genes[0::12], "second": genes[1::12]}
    generate(out, "default", x, cells, genes, sets)
    # Retain a small first bin followed by larger bins. The old shuffle and
    # conditional sample rules consume different numbers of random draws.
    pool = list(reversed(genes[:3] + genes[12:]))
    generate(out, "ordered", x, cells, genes, sets, seed=23, pool=pool, bins=9)
    generate(out, "cycle", x, cells, genes, {"S": sets["first"], "G2M": sets["second"]},
             seed=13, cycle=True)
    if VERSION != "1.9.1":
        generate(out, "excluded", x, cells, genes, sets, ref=False, seed=23)
    if VERSION == "1.13.0":
        generate(out, "generator", x, cells, genes, sets, generator=True, seed=7)


def strings(dataset):
    if isinstance(dataset, h5py.Group):
        if dataset.attrs["encoding-type"] != "nullable-string-array" or dataset["mask"][:].any():
            raise ValueError("Missing or unrecognized identities")
        dataset = dataset["values"]
    return dataset.asstr()[:].tolist()


def archived_case(out):
    checked(PROTOCOL.read_bytes(), "c2a8c1d52552d71d4a5f80914cb59005319bf59b288079ab14adb393f7007e7f")
    with ZipFile(ARCHIVE) as z:
        data = checked(z.read("original/reference.h5ad"),
                       "d0f1c11132cd91bb38749d074b3c33fc717e265dbe43b872c8fc2190a392e719")
    # The archive's raw.X already contains the pre-scaling expression values.
    with h5py.File(BytesIO(data), "r") as f:
        raw = f["raw/X"]
        if raw.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("Expected CSR raw.X")
        x = csr_matrix(tuple(raw[k][:] for k in ("data", "indices", "indptr")),
                       shape=tuple(raw.attrs["shape"])).toarray()
        cells = strings(f["obs"][f["obs"].attrs["_index"]])
        genes = strings(f["raw/var"][f["raw/var"].attrs["_index"]])
        stored = f["obs/score"][:]
    checked(x.T.astype("<f8").tobytes(),
            "0b94e0a9d0bc34105305f426287371e6606c89a35640b4b831af5267bf7ef8b8")
    generate(out, "archived", x, cells, genes, {"signature": [f"gene-{i:03}" for i in range(5)]},
             ref=False, size=4, bins=4, generator=True, seed=7, archived=stored)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    if VERSION not in {"1.9.1", "1.10.4", "1.13.0"}:
        raise ValueError(f"Unsupported Scanpy version {VERSION}")
    sc.settings.n_jobs = 1
    out.mkdir(parents=True)
    sources = {}
    if VERSION == "1.13.0":
        sc.settings.preset = "scanpy-v1"
        archived_case(out)
        checked(PBMC.read_bytes(), "1afd91a3e8edca5f7a5ecb9c6caed1a471b4046f51e6ad033677e42ffac11358")
        sources = {p.name: sha256(p.read_bytes()).hexdigest() for p in [ARCHIVE, PROTOCOL, PBMC]}
        pbmc = sc.datasets.pbmc68k_reduced()
        genes = pbmc.raw.var_names.tolist()
        # Fixed positions form a software test signature only.
        generate(out, "pbmc", pbmc.raw.X.toarray(), pbmc.obs_names.tolist(), genes,
                 {"panel": genes[::83]}, bins=12, size=17, ref=False, generator=True, seed=31)
    synthetic_cases(out)
    packages = ["scanpy", "anndata", "h5py", "numpy", "pandas", "scipy", "numba"]
    write_json(out / "meta.json", {
        "python": platform.python_version(),
        "versions": {p: version(p) for p in packages},
        "sources_sha256": sources,
        "donor": "Synthetic groups for testing summaries only",
        "files_sha256": {p.relative_to(out).as_posix(): sha256(p.read_bytes()).hexdigest()
                         for p in out.glob("*/*") if p.is_file()},
    })


if __name__ == "__main__":
    main()
