#!/usr/bin/env python3
"""Compare the packaged Java scorer with independent NumPy/SciPy matrix products."""
import argparse
import csv
import itertools
import json
from pathlib import Path
import subprocess
import tempfile
import warnings

import anndata
import numpy as np
import pandas as pd
from scipy import sparse


CASES = ("simple", "duplicate-axis", "ties", "nan", "all-nan-gene", "infinity", "precision")
METHODS = (("mean", 25, 50, 0), ("seurat", 5, 2, 0), ("seurat", 5, 2, 19),
           ("seurat", 25, 50, 3), ("seurat", 100, 0, 7))


def fixture(case, dtype, storage):
    shape = (13, 17)
    i, j = np.indices(shape)
    data = ((3 * i + 7 * j + 2 * i * j) % 23 - 4) / 9.0
    data[(i + j) % 3 == 0] = 0
    data[0] = 0
    genes = ["G" + str(index) for index in range(shape[1])]
    sets = {"A": ["G0", "G4", "G10", "G10", "absent"],
            "B": ["G1", "G2", "G3", "G13"],
            "empty": ["unmatched"], "C": ["G9", "G4"], "all": genes.copy()}
    if case == "duplicate-axis":
        genes[6] = genes[0]
    elif case == "ties":
        data[:, 1] = data[:, 0]
        data[:, 5] = data[:, 6]
        data[:, 8] = data[:, 3]
        data[:, 12] = data[:, 1]
    elif case == "nan":
        data[3, 11] = data[5, 1] = np.nan
    elif case == "all-nan-gene":
        data[:, 4] = np.nan
    elif case == "infinity":
        data[4, 1], data[8, 8] = np.inf, -np.inf
    elif case == "precision":
        data[:, 0] = [2**24, 1, -2**24, 2**24, 1, -2**24, 0, 1, 1, 2, 3, 4, 5]
        data[:, 1] = data[:, 0]
        data[12, 1] += 1e-7
    matrix = data.astype(dtype)
    if storage == "csr":
        matrix = sparse.csr_matrix(matrix)
    elif storage == "csc":
        matrix = sparse.csc_matrix(matrix)
    return matrix, genes, sets


def column_means(matrix):
    if not sparse.issparse(matrix):
        return np.nanmean(matrix, axis=0)
    missing = matrix.copy()
    missing.data = np.isnan(missing.data)
    missing.eliminate_zeros()
    observed = matrix.copy()
    observed.data[np.isnan(observed.data)] = 0
    observed.eliminate_zeros()
    count = observed.shape[0] - missing.sum(axis=0)
    return np.asarray(observed.sum(axis=0, dtype=np.float64) / count).ravel()


def expected(matrix, genes, groups, method, n_bins, control_size, seed):
    matched = {name: np.flatnonzero(np.isin(genes, group)) for name, group in groups.items()}
    matched = {name: indices for name, indices in matched.items() if indices.size}
    membership = np.zeros((len(genes), len(matched)))
    for column, indices in enumerate(matched.values()):
        membership[indices, column] = 1 / len(indices)
    means = matrix @ membership
    if method == "mean":
        return list(matched), means
    gene_means = column_means(matrix)
    ordered = np.sort(gene_means[~np.isnan(gene_means)])
    ranks = 1 + np.searchsorted(ordered, gene_means, side="left")
    bins = np.floor(ranks / np.rint(len(genes) / (n_bins - 1)))
    bins[np.isnan(gene_means)] = np.nan
    levels = np.unique(bins)
    rng = np.random.RandomState(seed)
    control_membership = np.zeros((len(genes), len(levels)))
    occupied = np.zeros((len(levels), len(matched)))
    for index, level in enumerate(levels):
        eligible = np.flatnonzero(bins == level)
        picked = rng.permutation(eligible)[:control_size]
        control_membership[picked, index] = 1
        for column, indices in enumerate(matched.values()):
            occupied[index, column] = np.any(bins[indices] == level)
    control_membership /= control_membership.sum(axis=0)
    occupied /= occupied.sum(axis=0)
    return list(matched), means - (matrix @ control_membership) @ occupied

def compare(args, folder):
    max_error = 0.0
    count = runs = nonfinite = 0
    for case, dtype, storage in itertools.product(args.cases, ("float32", "float64"), ("dense", "csr", "csc")):
        matrix, genes, sets = fixture(case, dtype, storage)
        cells = ["C" + str(i) for i in range(matrix.shape[0])]
        data = anndata.AnnData(matrix, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
        # Older AnnData constructors default to float32; preserve the requested fixture dtype.
        data.X = matrix
        expression = folder / "expression.h5ad"
        data.write_h5ad(expression)
        definition = folder / "sets.tsv"
        with definition.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(("set", "gene"))
            for name, symbols in sets.items():
                writer.writerows((name, gene) for gene in symbols)
        for method, bins, size, seed in METHODS:
            names, scores = expected(matrix, genes, sets, method, bins, size, seed)
            runs += 1
            output = folder / f"run-{runs}"
            command = [args.java, "-jar", str(args.jar), "drug2cell", "score", "--h5ad", str(expression),
                       "--sets", str(definition), "--method", method, "--out", str(output)]
            if method == "seurat":
                command += ["--n-bins", str(bins), "--ctrl-size", str(size), "--seed", str(seed)]
            run = subprocess.run(command, text=True, capture_output=True)
            if run.returncode:
                warning = output / "WARNINGS.md"
                reason = warning.read_text(encoding="utf-8") if warning.exists() else run.stderr
                raise RuntimeError(f"{case} {dtype} {storage} {method}: {reason}")
            actual = pd.read_csv(output / "scores.tsv", sep="\t", index_col=0)
            if list(actual.index) != cells or list(actual.columns) != names:
                raise AssertionError(f"Unexpected cell or set order in {case} {dtype} {storage}")
            values = actual.to_numpy(dtype=np.float64)
            np.testing.assert_allclose(values, scores, rtol=1e-12, atol=1e-9, equal_nan=True,
                                       err_msg=f"{case} {dtype} {storage} {method}, size={size}, seed={seed}")
            mask = np.isfinite(scores)
            if np.any(mask):
                max_error = max(max_error, float(np.max(np.abs(values[mask]-scores[mask]))))
            count += scores.size
            nonfinite += int((~mask).sum())
    return {"runs": runs, "cell_set_values": count, "nonfinite_scores": nonfinite, "max_finite_abs_error": max_error}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--cases", choices=CASES, nargs="+", default=CASES)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="omicsmatic-drug2cell-comparison-") as stage:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Variable names are not unique")
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                print(json.dumps(compare(args, Path(stage)), indent=2))


if __name__ == "__main__":
    main()
