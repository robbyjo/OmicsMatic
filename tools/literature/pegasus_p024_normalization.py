"""Compare the documented Pegasus and released Scanpy normalization on an original P024 count panel."""

import argparse
import gzip
import json
from importlib.metadata import version
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits


def read_matrix(path):
    with gzip.open(path, "rb") as source, threadpool_limits(limits=2):
        return io.mmread(source).T.tocsr()


def read_source(directory):
    matrix = read_matrix(directory / "matrix.mtx.gz")
    barcodes = pd.read_csv(directory / "barcodes.tsv.gz", sep="\t", header=None, dtype=str)[0].to_numpy()
    features = pd.read_csv(directory / "features.tsv.gz", sep="\t", header=None, dtype=str)[0].to_numpy()
    return matrix, barcodes, features


def run_scanpy(source, destination):
    import anndata
    import scanpy as sc

    if sc.__version__ != "1.9.1":
        raise ValueError("Use the study's reported Scanpy 1.9.1 release")
    counts, _, _ = read_source(source)
    obj = anndata.AnnData(counts.astype(np.float32))
    # Lines 181–182 of the study's released PsychAD_pegasus_end2end_1_qc.py.
    scaled = sc.pp.normalize_total(obj, target_sum=None, inplace=False)
    obj.X = sc.pp.log1p(scaled["X"], copy=True)
    sparse.save_npz(destination, obj.X.tocsr())


def run_pegasus(source, destination, percent):
    import pegasus as pg
    import pegasusio as pio

    if version("pegasuspy") != "1.7.0":
        raise ValueError("Use the study's reported Pegasus 1.7.0 release")
    counts, barcodes, features = read_source(source)
    obj = pio.UnimodalData({"barcodekey":barcodes}, {"featurekey":features}, {"X":counts},
                          genome="GRCh38", modality="rna")
    pg.identify_robust_genes(obj, percent_cells=percent)
    pg.log_norm(obj)
    destination.mkdir(parents=True, exist_ok=False)
    sparse.save_npz(destination / "matrix.npz", obj.X.tocsr())
    obj.var[["n_cells", "percent_cells", "robust"]].to_csv(destination / "gene-qc.tsv", sep="\t")
    obj.obs[["scale"]].to_csv(destination / "scales.tsv", sep="\t")


def same_structure(left, right):
    np.testing.assert_array_equal(left.indptr, right.indptr)
    np.testing.assert_array_equal(left.indices, right.indices)
    if left.shape != right.shape:
        raise ValueError("Matrix axes differ")


def compare(args):
    counts, barcodes, features = read_source(args.source)
    original = sparse.load_npz(args.original / "matrix.npz")
    with threadpool_limits(limits=2):
        actual = io.mmread(args.native / "matrix.mtx").T.tocsr()
    actual = actual.astype(np.float32)
    same_structure(actual, original)
    java_genes = pd.read_csv(args.native / "gene-qc.tsv", sep="\t", index_col=0)
    reference = pd.read_csv(args.original / "gene-qc.tsv", sep="\t", index_col=0)
    np.testing.assert_array_equal(java_genes.index, features)
    retained = java_genes.loc[java_genes["output_row"] > 0]
    emitted = pd.read_csv(args.native / "features.tsv", sep="\t", header=None, dtype=str)[0]
    np.testing.assert_array_equal(emitted, reference.index)
    np.testing.assert_array_equal(retained.index, reference.index)
    np.testing.assert_array_equal(retained.n_cells, reference.n_cells)
    np.testing.assert_allclose(retained.percent_cells, reference.percent_cells, atol=1e-12, rtol=1e-15)
    np.testing.assert_array_equal(retained.robust, reference.robust)
    java_scales = pd.read_csv(args.native / "cell-scales.tsv", sep="\t", index_col=0, float_precision="round_trip")
    scales = pd.read_csv(args.original / "scales.tsv", sep="\t", index_col=0, float_precision="round_trip")
    emitted_cells = pd.read_csv(args.native / "barcodes.tsv", sep="\t", header=None, dtype=str)[0]
    np.testing.assert_array_equal(emitted_cells, barcodes)
    np.testing.assert_array_equal(java_scales.index, barcodes)
    np.testing.assert_array_equal(scales.index, barcodes)
    np.testing.assert_array_equal(java_scales.scale, scales.scale)
    ulps = np.abs(actual.data.view(np.int32).astype(np.int64) - original.data.view(np.int32))
    if ulps.max(initial=0) > 2:
        raise ValueError(f"Maximum float32 difference of {ulps.max()} ULP exceeds the declared tolerance")
    scanpy = sparse.load_npz(args.scanpy)[:, java_genes["output_row"].to_numpy() > 0].tocsr()
    same_structure(actual, scanpy)
    delta = np.abs(scanpy.data.astype(np.float64) - original.data)
    report = dict(cells=counts.shape[0], input_genes=counts.shape[1], retained_genes=actual.shape[1],
                  robust_genes=int(retained.robust.sum()), stored_entries=actual.nnz, count_sum=int(counts.sum()),
                  cell_and_feature_axes_match=True, scales_exact=True, sparse_structure_exact=True,
                  identical_float32_entries=int(np.count_nonzero(ulps == 0)), max_float32_ulp=int(ulps.max(initial=0)),
                  max_absolute_difference=float(np.abs(actual.data - original.data).max(initial=0)),
                  pegasus_target=100000, scanpy_median_positive_depth=float(np.median(np.asarray(counts.sum(axis=1)).ravel())),
                  scanpy_different_entries=int(np.count_nonzero(delta)), scanpy_median_abs_difference=float(np.median(delta)),
                  scanpy_max_abs_difference=float(delta.max(initial=0)), versions={"pegasuspy":"1.7.0","scanpy":"1.9.1"})
    args.result.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("scanpy", "pegasus", "compare"):
        cmd = commands.add_parser(name)
        cmd.add_argument("--source", type=Path, required=True)
        if name == "compare":
            for key in ("native", "original", "scanpy", "result"):
                cmd.add_argument("--" + key, type=Path, required=True)
        else:
            cmd.add_argument("--out", type=Path, required=True)
        if name == "pegasus":
            cmd.add_argument("--percent-cells", type=float, default=0.05)
    args = parser.parse_args()
    if args.command == "pegasus":
        run_pegasus(args.source, args.out, args.percent_cells)
    elif args.command == "scanpy":
        run_scanpy(args.source, args.out)
    else:
        compare(args)


if __name__ == "__main__":
    main()
