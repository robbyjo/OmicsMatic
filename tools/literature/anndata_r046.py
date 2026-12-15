"""Replay the eight GSE164241 samples used in the Pan-GI atlas AnnData concatenation."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits


SAMPLES = (
    "GSM5005058_PD134", "GSM5005059_PD153", "GSM5005060_PD161", "GSM5005061_PD161b",
    "GSM5005062_PD164", "GSM5177042_PD164b", "GSM5177043_PD164c", "GSM5177044_PD170",
)
AUTHOR_SHAPE = (45712, 33694)


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_inputs(directory, manifest):
    with manifest.open(encoding="utf-8", newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    if len(records) != 24 or len({r["filename"] for r in records}) != 24:
        raise ValueError("The source manifest must contain the 24 unique GEO files")
    for row in records:
        path = directory / row["filename"]
        if path.stat().st_size != int(row["bytes"]) or file_sha256(path) != row["sha256"]:
            raise ValueError(f"Input size or SHA-256 differs for {path.name}")


def read_sample(directory, sample):
    patient = sample.split("_", 1)[1]
    feature_file = directory / (sample + "_features.tsv.gz")
    if not feature_file.exists():
        feature_file = directory / (sample + "_genes.tsv.gz")
    with gzip.open(directory / (sample + "_matrix.mtx.gz"), "rb") as handle:
        x = io.mmread(handle).T.tocsr()
    obs = pd.read_csv(directory / (sample + "_barcodes.tsv.gz"), sep="\t", header=None, index_col=0)
    var = pd.read_csv(feature_file, sep="\t", header=None, index_col=0)
    obs.index = patient + "_" + obs.index
    return ad.AnnData(x, obs=obs, var=var)


def array_digest(array):
    return hashlib.sha256(memoryview(np.ascontiguousarray(array)).cast("B")).hexdigest()


def canonical(matrix):
    if not sparse.issparse(matrix):
        raise ValueError("Expected a sparse expression matrix")
    csr = matrix.tocsr(copy=False)
    csr.sum_duplicates()
    csr.sort_indices()
    return csr


def axis_digest(index):
    return hashlib.sha256("\n".join(index).encode("utf-8")).hexdigest()


def compare(expected, actual):
    if expected.shape != AUTHOR_SHAPE or actual.shape != expected.shape:
        raise ValueError(f"Dimensions differ: published {AUTHOR_SHAPE}, direct {expected.shape}, packaged {actual.shape}")
    for source, output in ((expected.obs, actual.obs), (expected.var, actual.var)):
        index_name = source.index.name
        if isinstance(index_name, int):
            index_name = str(index_name)
        pd.testing.assert_frame_equal(source.rename_axis(index=index_name), output)
    for slot in ("layers", "obsm", "obsp", "varm", "varp", "uns"):
        if len(getattr(expected, slot)) or len(getattr(actual, slot)):
            raise ValueError(f"Unexpected nonempty annotation slot {slot}")
    if expected.raw is not None or actual.raw is not None:
        raise ValueError("Unexpected raw expression slot")
    left, right = canonical(expected.X), canonical(actual.X)
    for name in ("indptr", "indices", "data"):
        a, b = getattr(left, name), getattr(right, name)
        if a.dtype != b.dtype:
            raise ValueError(f"Different {name} data types: {a.dtype}, {b.dtype}")
        np.testing.assert_array_equal(a, b, err_msg=name)
    return {"cells": actual.n_obs, "features": actual.n_vars, "stored_counts": int(right.nnz),
            "sum_counts": int(right.data.sum()), "matrix_dtype": str(right.dtype),
            "obs_index_sha256": axis_digest(actual.obs_names), "var_index_sha256": axis_digest(actual.var_names),
            "csr_sha256": {key: array_digest(getattr(right, key)) for key in ("indptr", "indices", "data")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True, help="directory with the 24 original GEO files")
    parser.add_argument("--work-dir", type=Path, required=True, help="fresh output directory")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    default_manifest = Path(__file__).resolve().parents[2] / "docs/literature/anndata/R046-INPUTS.tsv"
    parser.add_argument("--source-manifest", type=Path, default=default_manifest)
    args = parser.parse_args()
    work = args.work_dir.resolve()
    jar = args.jar.resolve(strict=True)
    verify_inputs(args.data_dir, args.source_manifest)
    work.mkdir(parents=True, exist_ok=False)
    batches = []
    samples = []
    manifest = ["key\tpath"]
    with threadpool_limits(limits=2):
        for sample in SAMPLES:
            obj = read_sample(args.data_dir, sample)
            batches.append(obj)
            samples.append({"sample": sample, "cells": obj.n_obs, "features": obj.n_vars, "stored_counts": int(obj.X.nnz)})
            filename = work / (sample + ".h5ad")
            # The headerless GEO tables use integer field labels. H5AD keys must be strings.
            obs = obj.obs.rename_axis(index=str(obj.obs.index.name))
            var = obj.var.rename(columns=str).rename_axis(index=str(obj.var.index.name))
            ad.AnnData(obj.X, obs=obs, var=var).write_h5ad(filename, compression="lzf")
            manifest.append(f"{sample}\t{filename}")
        # Match the pinned authors' call on the unpersisted, ordered list.
        expected = ad.concat(batches, axis=0)
        del batches
    inputs = work / "batches.tsv"
    inputs.write_text("\n".join(manifest)+"\n", encoding="utf-8")
    result = work / "packaged"
    cmd = [args.java, "-jar", str(jar), "anndata", "concat-original", "--inputs", str(inputs),
           "--python", sys.executable, "--expected-version", ad.__version__, "--out", str(result),
           "--no-config", "--no-log"]
    with (work / "cli.log").open("w", encoding="utf-8") as handle:
        subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
    actual = ad.read_h5ad(result / "data.h5ad")
    report = compare(expected, actual)
    report["packaged_jar_sha256"] = file_sha256(jar)
    report.update(anndata_version=ad.__version__, samples=samples, exact_matrix_and_axis_comparison=True,
                  verified_author_dimensions=list(AUTHOR_SHAPE),
                  h5ad_field_labels="Serialized integer GEO table field labels as strings; retained index values and order.")
    (work / "comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
