"""Compare OmicsMatic's Pegasus adapters with direct calls to one original release.

Run with an isolated Python containing pegasuspy 1.5.0, 1.7.0, 1.8.1 or 1.10.1.
Supply the original 10x filtered PBMC3k and PBMC6k matrix archives from Cell
Ranger 1.1.0, or use --r045-counts to replay the original study sample. A
single CPU thread and seed 0 are used for numerical comparisons.
"""

# Set thread counts before importing numerical libraries that initialize thread pools.
# ruff: noqa: E402
import argparse
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
from importlib.metadata import version
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[variable] = "1"
os.environ["MPLBACKEND"] = "Agg"

import anndata as ad
import numpy as np
import pandas as pd
import pegasus as pg
import pegasusio as pio
from scipy import io as scipy_io, sparse

SOURCE_HASHES = {
    "PBMC3k": "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5",
    "PBMC6k": "b03fd75b2ef94382cee109c2dc00729783759a86e9b060bffd9bcf51280e7a50",
}


def digest(path):
    hasher = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(1048576), b""):
            hasher.update(block)
    return hasher.hexdigest()


def read_10x(path, label):
    if digest(path) != SOURCE_HASHES[label]:
        raise ValueError(f"Unexpected 10x {label} archive SHA-256")
    with tarfile.open(path) as archive:
        members = {Path(m.name).name: m for m in archive if m.isfile()}
        matrix = scipy_io.mmread(io.BytesIO(archive.extractfile(members["matrix.mtx"]).read()))
        counts = matrix.T.tocsr().astype(np.int32)
        genes = pd.read_csv(
            archive.extractfile(members["genes.tsv"]), sep="\t", header=None, keep_default_na=False
        )
        barcodes = archive.extractfile(members["barcodes.tsv"]).read().decode().splitlines()
    obs = pd.DataFrame(
        {"Source": label, "Channel": label},
        index=pd.Index([f"{label}-{b}" for b in barcodes], name="barcodekey"),
    )
    var = pd.DataFrame(
        {"featureid": genes.iloc[:, 0].values}, index=pd.Index(genes.iloc[:, 1].values, name="featurekey")
    )
    data = ad.AnnData(counts, obs=obs, var=var, uns={"genome": "hg19", "modality": "rna"})
    data.var_names_make_unique()
    return data


def prepare(three, six, dest):
    left = read_10x(three, "PBMC3k")
    right = read_10x(six, "PBMC6k")
    pd.testing.assert_frame_equal(left.var, right.var)
    raw = dest / "pbmc3k-counts.h5ad"
    left.write_h5ad(raw, compression="gzip")
    panels = [lib[np.linspace(0, lib.n_obs - 1, 256, dtype=int)].copy() for lib in (left, right)]
    combined = ad.concat(panels, axis=0, merge="first", uns_merge="first")
    mixed = dest / "two-libraries-counts.h5ad"
    combined.write_h5ad(mixed, compression="gzip")
    data = pio.read_input(str(mixed))
    pg.qc_metrics(data, mito_prefix="MT-")
    pg.identify_robust_genes(data)
    pg.log_norm(data)
    pg.calc_signature_score(data, "cell_cycle_human")
    normalized = dest / "two-libraries-normalized.h5ad"
    write_control(data, normalized)
    return raw, normalized


def write_control(data, path):
    obj = data.current_data().to_anndata()
    # Pegasus caches dense preprocessing work arrays in uns. They are reproducible from X.
    for key in list(obj.uns):
        if key.startswith("_tmp_fmat_"):
            del obj.uns[key]
    obj.write_h5ad(path, compression="gzip")


def compare_value(path, left, right):
    if sparse.issparse(left):
        if not sparse.issparse(right) or left.shape != right.shape or left.dtype != right.dtype:
            raise AssertionError(f"Sparse format or dimensions differ in {path}")
        a, b = left.tocsr(copy=True), right.tocsr(copy=True)
        a.sort_indices()
        b.sort_indices()
        np.testing.assert_array_equal(a.indptr, b.indptr, err_msg=path)
        np.testing.assert_array_equal(a.indices, b.indices, err_msg=path)
        left, right = a.data, b.data
    elif isinstance(left, pd.DataFrame):
        pd.testing.assert_frame_equal(left, right, check_exact=True)
        return
    elif isinstance(left, dict):
        if set(left) != set(right):
            raise AssertionError(f"Dictionary keys differ in {path}")
        for key in left:
            compare_value(f"{path}/{key}", left[key], right[key])
        return
    left, right = np.asarray(left), np.asarray(right)
    if left.shape != right.shape or left.dtype.kind != right.dtype.kind:
        raise AssertionError(f"Array shape or type differs in {path}")
    if left.dtype.kind in "fc":
        np.testing.assert_allclose(left, right, rtol=1e-6, atol=1e-7, equal_nan=True, err_msg=path)
    else:
        np.testing.assert_array_equal(left, right, err_msg=path)


def compare_outputs(expected_path, actual_path):
    expected, actual = ad.read_h5ad(expected_path), ad.read_h5ad(actual_path)
    for slot in ("X", "obs", "var"):
        compare_value(slot, getattr(expected, slot), getattr(actual, slot))
    for slot in ("obsm", "varm", "obsp", "varp", "layers", "uns"):
        left, right = getattr(expected, slot), getattr(actual, slot)
        if set(left) != set(right):
            raise AssertionError(f"Keys in {slot} differ: {set(left) ^ set(right)}")
        for name in left:
            compare_value(f"{slot}/{name}", left[name], right[name])
    if (expected.raw is None) != (actual.raw is None):
        raise AssertionError("Raw matrix presence differs")
    if expected.raw is not None:
        pd.testing.assert_frame_equal(expected.raw.var, actual.raw.var)
        pd.testing.assert_index_equal(expected.raw.obs_names, actual.raw.obs_names)
        compare_value("raw/X", expected.raw.X, actual.raw.X)
    return {
        "cells": actual.n_obs,
        "features": actual.n_vars,
        "direct_sha256": digest(expected_path),
        "packaged_sha256": digest(actual_path),
        "compared_obsm": list(actual.obsm),
        "compared_obsp": list(actual.obsp),
    }


def direct_qc(path, keep):
    data = pio.read_input(str(path))
    pg.qc_metrics(data, min_genes=300, max_genes=2000, mito_prefix="MT-", percent_mito=8)
    if keep:
        pg.filter_data(data)
    return data


def direct_normalization(path):
    data = pio.read_input(str(path))
    pg.identify_robust_genes(data, percent_cells=0.05)
    pg.log_norm(data, norm_count=100000.0)
    return data


def direct_atlas(path, mask=None, names=None):
    import matplotlib.pyplot as plt

    data = pio.read_input(str(path))
    features = mask or "highly_variable_features"
    if names is not None:
        with gzip.open(names, "rt", encoding="utf8") as source:
            data.var[features] = data.var.index.isin([line.rstrip("\n") for line in source])
    pg.pca(data, n_components=30, features=features, n_jobs=1, random_state=0)
    pg.elbowplot(data)
    plt.close("all")
    n = min(30, int(data.uns["pca_ncomps"]))
    rep = pg.regress_out(data, attrs=["n_counts", "percent_mito", "cycle_diff"], rep="pca")
    rep = pg.run_harmony(
        data, batch="Source", rep=rep, n_comps=n, max_iter_harmony=20, n_jobs=1, random_state=0
    )
    pg.neighbors(data, K=100, rep=rep, n_comps=n, n_jobs=1, random_state=0, use_cache=False, dist="l2")
    pg.umap(data, rep=rep, rep_ncomps=n, n_neighbors=100, n_jobs=1, random_state=0)
    return data


def direct_r045(path, mode):
    data = pio.read_input(str(path))
    if mode == "published":
        pg.highly_variable_features(data, consider_batch=True)
    else:
        pg.highly_variable_features(data, batch="Channel", n_jobs=1)
    pg.pca(data, n_jobs=1, random_state=0)
    rep = pg.run_harmony(data, n_jobs=1, random_state=0)
    pg.neighbors(data, rep=rep, full_speed=True, n_jobs=1, random_state=0)
    pg.leiden(data, rep=rep, random_state=0)
    pg.umap(data, rep=rep, full_speed=True, n_jobs=1, random_state=0)
    return data


def direct_cluster(path, dest, method):
    from pegasus.commands.Clustering import Clustering

    directory = dest / ("direct-" + method)
    directory.mkdir()
    Clustering(
        [
            "cluster",
            "--output-h5ad",
            "--" + method,
            "--pca-n",
            "20",
            "--knn-K",
            "25",
            "--select-hvf-ngenes",
            "500",
            "--threads",
            "1",
            "--random-state",
            "0",
            str(path),
            str(directory / "sample"),
        ]
    ).execute()
    files = list(directory.glob("sample.*.h5ad"))
    if len(files) != 1:
        raise ValueError(f"Found {len(files)} cluster outputs")
    return files[0]


def prepare_r045(path, dest):
    """Verify the deposited MS0007NN count matrix and prepare the source workflow input."""
    data = pio.read_input(str(path))
    if data.shape != (7596, 27982) or "Channel" not in data.obs or set(data.obs["Channel"]) != {"MS0007NN"}:
        raise ValueError(
            "Expected the complete deposited MS0007NN sample and its Channel observation label"
        )
    matrix = data.X
    if not sparse.issparse(matrix) or matrix.nnz != 20104651:
        raise ValueError("Expected 20,104,651 stored raw measurements")
    for start in range(0, matrix.nnz, 500000):
        block = matrix.data[start : start + 500000]
        if not np.all(np.isfinite(block)) or np.any(block < 0) or not np.all(block == np.floor(block)):
            raise ValueError("Expected nonnegative integral UMI counts")
    if int(matrix.sum()) != 58011806:
        raise ValueError("The source count total differs from the deposited sample")
    pg.identify_robust_genes(data)
    pg.log_norm(data)
    path = dest / "R045-MS0007NN-normalized.h5ad"
    write_control(data, path)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--pbmc3k", type=Path)
    parser.add_argument("--pbmc6k", type=Path)
    parser.add_argument(
        "--r045-counts", type=Path, help="Extracted MS0007NN H5AD with original Channel labels"
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--cases", help="Run only these comma-separated case names")
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    edition = version("pegasuspy")
    if edition not in {"1.5.0", "1.7.0", "1.8.1", "1.10.1"}:
        parser.error(f"Unsupported reference edition {edition}")
    jar = args.jar.resolve(strict=True)
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    selected = set(args.cases.split(",")) if args.cases else None
    if args.r045_counts:
        paper_cases = {"r045-published", "r045-channel"}
        if edition != "1.5.0" or args.pbmc3k or args.pbmc6k or (selected and not selected <= paper_cases):
            parser.error("--r045-counts requires Pegasus 1.5.0 and the two paper-specific cases")
        selected = selected or paper_cases
        raw = args.r045_counts.resolve(strict=True)
        normalized = prepare_r045(raw, dest)
    else:
        if not args.pbmc3k or not args.pbmc6k:
            parser.error("Supply both 10x archives or use --r045-counts")
        raw, normalized = prepare(args.pbmc3k, args.pbmc6k, dest)
    attempted = set()
    report = {
        "package_sha256": digest(jar),
        "pegasuspy": edition,
        "pegasusio": version("pegasusio"),
        "cases": {},
    }

    def run(name, operation, path, options, reference, expected_exit=0):
        if selected is not None and name not in selected:
            return
        attempted.add(name)
        direct = dest / (name + "-direct.h5ad")
        record = report["cases"][name] = {}
        if expected_exit:
            try:
                reference()
            except TypeError as error:
                if "consider_batch" not in str(error):
                    raise
                record["original_error"] = str(error)
            else:
                raise AssertionError("Pegasus unexpectedly accepted consider_batch=True")
        else:
            value = reference()
            if isinstance(value, Path):
                shutil.copyfile(value, direct)
            else:
                write_control(value, direct)
        out = dest / name
        cmd = [
            args.java,
            "-jar",
            str(jar),
            "pegasus",
            operation,
            "--input",
            str(path),
            "--out",
            str(out),
            "--expected-version",
            edition,
            "--python",
            sys.executable,
            "--no-config",
            "--no-log",
        ]
        for key, val in options.items():
            cmd.extend(["--" + key, str(val).lower() if isinstance(val, bool) else str(val)])
        with (dest / (name + ".log")).open("w") as log:
            proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode != expected_exit:
            raise RuntimeError(
                f"{name} exited {proc.returncode}, expected {expected_exit}. See {dest / (name + '.log')}"
            )
        record["exit"] = proc.returncode
        if expected_exit:
            if (out / "data.h5ad").exists() or "FAIL2" not in (out / "WARNINGS.md").read_text():
                raise AssertionError("Expected a documented failure with no output H5AD")
        else:
            record.update(compare_outputs(direct, out / "data.h5ad"))
        (dest / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
        print(f"{name} passed", flush=True)

    if edition in {"1.7.0", "1.8.1"}:
        opt = {"min-genes": 300, "max-genes": 2000, "mito-prefix": "MT-", "percent-mito": 8}
        run("qc", "qc-original", raw, opt, lambda: direct_qc(raw, False))
        run("qc-filter", "qc-original", raw, dict(opt, filter=True), lambda: direct_qc(raw, True))
        run("normalize", "normalize-original", raw, {}, lambda: direct_normalization(raw))
        for profile in ["cell_cycle_human", "mitochondrial_genes_human", "ribosomal_genes_human"]:

            def score(profile=profile):
                data = pio.read_input(str(normalized))
                pg.calc_signature_score(data, profile, n_bins=50, random_state=0)
                return data

            run("signature-" + profile, "signature-original", normalized, {"signature": profile}, score)
    if edition in {"1.7.0", "1.10.1"}:

        def pca():
            data = pio.read_input(str(normalized))
            pg.pca(data, n_components=20, n_jobs=1, random_state=0)
            return data

        run("pca", "pca-original", normalized, {"components": 20, "threads": 1}, pca)
        run(
            "atlas",
            "atlas-original",
            normalized,
            {"components": 30, "neighbors": 100, "threads": 1},
            lambda: direct_atlas(normalized),
        )
        for name, minimum, mark in [("doublets", 100, True), ("doublets-small-groups", 300, False)]:

            def score_doublets(minimum=minimum, mark=mark):
                data = pio.read_input(str(normalized))
                pg.infer_doublets(
                    data,
                    channel_attr="Channel",
                    min_cell=minimum,
                    n_prin_comps=20,
                    n_jobs=1,
                    random_state=0,
                    plot_hist=None,
                )
                if mark:
                    pg.mark_doublets(data)
                return data

            run(
                name,
                "doublets-original",
                normalized,
                {
                    "channel-attr": "Channel",
                    "min-cells": minimum,
                    "components": 20,
                    "threads": 1,
                    "mark": mark,
                },
                score_doublets,
            )
        if selected is None or "singlets" in selected:
            labeled = dest / "marked-input.h5ad"
            write_control(score_doublets(100, True), labeled)

            def select_singlets():
                data = pio.read_input(str(labeled))
                pg.qc_metrics(data, select_singlets=True, mito_prefix="MT-")
                pg.filter_data(data)
                return data

            run(
                "singlets",
                "qc-original",
                labeled,
                {"select-singlets": True, "filter": True, "mito-prefix": "MT-"},
                select_singlets,
            )
    if edition == "1.10.1" and (selected is None or selected & {"atlas-6000", "atlas-feature-list"}):
        data = pio.read_input(str(normalized))
        pg.highly_variable_features(data, n_top=6000, n_jobs=1)
        data.var["measured_6000_hvf"] = data.var["highly_variable_features"].copy()
        data.var["highly_variable_features"] = data.var["robust"].copy()
        masked = dest / "measured-6000-hvf.h5ad"
        write_control(data, masked)
        run(
            "atlas-6000",
            "atlas-original",
            masked,
            {"features": "measured_6000_hvf", "threads": 1},
            lambda: direct_atlas(masked, mask="measured_6000_hvf"),
        )
        genes = data.var.index[data.var["measured_6000_hvf"]].to_numpy(copy=True)
        if len(genes) != 6000:
            raise AssertionError(f"Expected to select 6000 features, found {len(genes)}")
        np.random.default_rng(413).shuffle(genes)
        names = dest / "shuffled-6000.txt.gz"
        with gzip.open(names, "wt", encoding="utf8") as f:
            f.write("\n".join([*genes.tolist(), "NO_MATCH_TEST_1"]) + "\n")
        run(
            "atlas-feature-list",
            "atlas-original",
            masked,
            {"feature-list": names, "threads": 1},
            lambda: direct_atlas(masked, names=names),
        )
    if edition == "1.5.0":
        for mode in ("published", "channel"):
            run(
                "r045-" + mode,
                "r045-original",
                normalized,
                {"hvf-mode": mode, "threads": 1, "seed": 0},
                lambda mode=mode: direct_r045(normalized, mode),
                2 if mode == "published" else 0,
            )
        for method in ("leiden", "louvain"):
            run(
                "cluster-" + method,
                "cluster-original",
                raw,
                {
                    "method": method,
                    "components": 20,
                    "neighbors": 25,
                    "top-features": 500,
                    "threads": 1,
                    "seed": 0,
                },
                lambda method=method: direct_cluster(raw, dest, method),
            )
    if selected is not None and attempted != selected:
        parser.error(f"Unknown case(s) for {edition}: {sorted(selected - attempted)}")


if __name__ == "__main__":
    main()
