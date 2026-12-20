#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Open DLPFC comparison for the P021 subset and batch-aware HVG operations.

Place the three public files in FILES under TMPDIR, retaining their basenames.
Run compare.py prepare TMPDIR, then use TMPDIR/input.h5ad in the packaged
command. Run compare.py verify TMPDIR RESULTDIR to produce comparison.json.
No helper code or original Synapse cohort is downloaded or executed.
"""

import argparse
import gzip
import hashlib
import json
import platform
import re
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy
from scipy import sparse


SECTIONS = ("151673", "151674")
H5 = "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/"
GTF = "gencode.v32.annotation.gtf.gz"
FILES = {
    "151673_filtered_feature_bc_matrix.h5": (
        H5, 12887164, "216e8010e1c313925afa0f174207da7c8947497c960e81b07edbd16176460413"),
    "151674_filtered_feature_bc_matrix.h5": (
        H5, 15416986, "0ecbabdb0ea98893f41bf7b557d8de50f1e9833eb2e55b69740b85b985c01880"),
    GTF: ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/",
          43097815, "da9dc827e9a111c9bde60c55f55b7d37ffebc4649fc01f0745a670240e939ed4"),
}
HVG = dict(flavor="cell_ranger", min_mean=0.0125, max_mean=3.0, min_disp=0.5,
           n_top_genes=6000, inplace=False, subset=False)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def sources(tmp):
    pins = {}
    for name, (base, size, expected) in FILES.items():
        path = tmp / name
        require(path.stat().st_size == size and sha(path) == expected, "Input changed: " + name)
        pins[name] = dict(url=base + name, bytes=size, sha256=expected)
    return pins


def stable_id(value):
    return re.sub(r"\.\d+(?=_PAR_Y$|$)", "", value)


def annotation(gtf):
    genes = {}
    with gzip.open(gtf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, kind, *rest = line.rstrip("\n").split("\t")
            if kind == "gene":
                fields = dict(re.findall(r'(\w+) "([^"]+)";', rest[-1]))
                gene = stable_id(fields["gene_id"])
                chrom = chrom.removeprefix("chr")
                entry = ("MT" if chrom == "M" else chrom, fields["gene_type"])
                require(genes.setdefault(gene, entry) == entry, "Conflicting annotation for " + gene)
    return genes


def prepare(tmp):
    """Use the public sections as the Source groups, with a shared feature axis."""
    dest = tmp / "input.h5ad"
    require(not dest.exists(), "Refusing to replace input.h5ad")
    genes = annotation(tmp / GTF)
    matrices, spots, groups = [], [], []
    ids = None
    for section in SECTIONS:
        with h5py.File(tmp / (section + "_filtered_feature_bc_matrix.h5"), "r") as h5:
            m = h5["matrix"]
            features = pd.Index(m["features/id"].asstr()[:])
            if ids is None:
                ids = features
            require(ids.is_unique and ids.equals(features), "Feature axes differ or repeat")
            barcodes = m["barcodes"].asstr()[:]
            spots.extend(section + ":" + barcode for barcode in barcodes)
            groups.extend([section] * len(barcodes))
            # 10x stores features by spots in CSC, so the transpose is CSR.
            x = sparse.csr_matrix((m["data"][:], m["indices"][:], m["indptr"][:]),
                                  shape=tuple(m["shape"][:][::-1]))
            x.sort_indices()
            require(x.has_canonical_format and x.shape == (len(barcodes), len(ids))
                    and x.data.min() > 0 and x.data.max() < 2**24, "Unexpected 10x counts")
            matrices.append(x.astype(np.float32))
    require(len(set(spots)) == len(spots), "Repeated section/spot pair")
    obs = pd.DataFrame({"Source": pd.Categorical(groups, categories=SECTIONS)}, index=spots)
    var = pd.DataFrame([genes.get(stable_id(g), ("unmapped", "unmapped")) for g in ids],
                       columns=["gene_chrom", "gene_type"], index=ids)
    counts = sparse.vstack(matrices, format="csr")
    matrices.clear()
    require(counts.has_canonical_format and np.all(counts.getnnz(axis=1) > 0), "Empty spots")
    a = ad.AnnData(X=counts.copy(), obs=obs, var=var)
    a.raw = ad.AnnData(X=counts, obs=obs.copy(), var=var.copy())
    sc.pp.normalize_total(a, target_sum=10000)
    sc.pp.log1p(a)
    require(a.X.dtype == np.float32 and a.X.has_canonical_format, "Expected float32 CSR")
    a.write_h5ad(dest)
    receipt = dict(input_sha256=sha(dest), spots=a.n_obs, features=a.n_vars,
                   unmapped=int(var.gene_type.eq("unmapped").sum()), nnz=int(counts.nnz),
                   umi=int(counts.sum(dtype=np.float64)), section_spots=obs.Source.value_counts().to_dict())
    with (tmp / "prepared.json").open("x", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(json.dumps(receipt))


def compare_matrix(want, got):
    require(sparse.isspmatrix_csr(got) and got.has_canonical_format, "Expected canonical CSR")
    require(want.shape == got.shape and got.dtype == want.dtype, "Matrix shape or dtype mismatch")
    return dict(shape=list(want.shape), dtype=str(got.dtype), nnz=int(got.nnz),
                expected_nnz=int(want.nnz), unequal_values=int((got != want).nnz))


def selected(reference, batch):
    table = sc.pp.highly_variable_genes(reference, batch_key=batch, **HVG)
    return reference.var_names[table["highly_variable"].to_numpy()].tolist()


def compare_genes(path, reference, report):
    """Compare the complete table, including unselected genes and missing values."""
    floats = ["means", "dispersions", "dispersions_norm"]
    batches = "highly_variable_nbatches"
    flags = ["highly_variable_intersection", "highly_variable"]
    actual = pd.read_csv(path, sep="\t", dtype=str, na_filter=False, skip_blank_lines=False)
    require(actual.columns.tolist() == ["gene", *floats, batches, *flags], "Unexpected genes.tsv header")
    checks = dict(rows=len(actual), expected_rows=len(reference), absolute_tolerance=1e-10)
    report["genes"] = checks
    require(len(actual) == len(reference), "genes.tsv row count differs")
    checks["gene_order_mismatches"] = int(np.count_nonzero(actual["gene"].to_numpy() != reference.index.to_numpy()))
    for col in floats:
        got = actual[col].to_numpy(dtype=np.float64)
        want = reference[col].to_numpy(dtype=np.float64)
        finite = np.isfinite(want) & np.isfinite(got)
        err = np.abs(got[finite] - want[finite])
        checks[col] = dict(
            expected_nan=int(np.isnan(want).sum()), actual_nan=int(np.isnan(got).sum()),
            nan_mismatches=int(np.count_nonzero(np.isnan(want) != np.isnan(got))),
            infinity_mismatches=int(np.count_nonzero((np.isinf(want) | np.isinf(got)) & (want != got))),
            finite_pairs=int(finite.sum()), max_abs_error=float(err.max(initial=0.0)),
            over_tolerance=int(np.count_nonzero(err > checks["absolute_tolerance"])))
    for col in [batches, *flags]:
        if col == batches:
            expected = reference[col].astype("int64").astype(str)
        else:
            expected = reference[col].map({True: "true", False: "false"})
        checks[col] = dict(mismatches=int(np.count_nonzero(actual[col].to_numpy() != expected.to_numpy())))
    require(checks["gene_order_mismatches"] == 0, "genes.tsv gene order differs")
    for col in floats:
        stats = checks[col]
        require(not (stats["nan_mismatches"] or stats["infinity_mismatches"] or stats["over_tolerance"]),
                "genes.tsv differs for " + col)
    for col in [batches, *flags]:
        require(checks[col]["mismatches"] == 0, "genes.tsv differs for " + col)


def verify(tmp, result, report):
    prepared = json.loads((tmp / "prepared.json").read_text(encoding="utf-8"))
    source, subset, marker = tmp / "input.h5ad", result / "subset.h5ad", result / "AGING_hvg6k.txt"
    report["prepared"] = prepared
    genes = result / "genes.tsv"
    report["sha256"] = {p.name: sha(p) for p in (source, subset, marker, genes)}
    require(prepared["input_sha256"] == report["sha256"][source.name], "Prepared H5AD changed")
    a = ad.read_h5ad(source)
    require(a.raw is not None and a.raw.var_names.equals(a.var_names), "Input raw axis mismatch")
    keep = (a.var.gene_type.eq("protein_coding") & ~a.var.gene_chrom.isin(["MT", "X", "Y"])).to_numpy()
    require(keep.sum() == 18898 and a.n_vars == 33538, "Unexpected GENCODE v32 selection")
    # Normal AnnData slicing retains all raw genes. Explicitly apply the same mask
    # to the independent raw count matrix for this helper's raw=True convention.
    x, counts = a.X[:, keep], a.raw.X[:, keep]
    expected = ad.AnnData(X=x, obs=a.obs.copy(), var=a.var.loc[keep].copy())
    del a
    observed = ad.read_h5ad(subset)
    require(observed.raw is not None, "Missing raw counts")
    axes = dict(spots=observed.obs_names.equals(expected.obs_names),
                features=observed.var_names.equals(expected.var_names),
                raw_features=observed.raw.var_names.equals(expected.var_names),
                source=observed.obs["Source"].equals(expected.obs["Source"]))
    report["axis_matches"] = axes
    require(all(axes.values()), "Spot, feature, raw or Source ordering differs")
    for frame in (observed.var, observed.raw.var):
        for key in ("gene_chrom", "gene_type"):
            require(frame[key].tolist() == expected.var[key].tolist(), key + " differs")
    report["X"] = compare_matrix(x, observed.X)
    report["raw"] = compare_matrix(counts, observed.raw.X)
    del observed
    first = counts[expected.obs.Source.eq(SECTIONS[0]).to_numpy()]
    report["retained_counts"] = int(counts.sum(dtype=np.float64))
    require(first.shape == (3639, 18898) and first.nnz == 7529103
            and first.sum(dtype=np.float64) == 13180554, "151673 differs from published project control")
    del first
    table = sc.pp.highly_variable_genes(expected, batch_key="Source", **HVG)
    require(table.index.equals(expected.var_names), "Scanpy reference order differs from input")
    want = table.index[table["highly_variable"].to_numpy()].tolist()
    got = marker.read_text(encoding="utf-8").splitlines()
    target = set(want)
    report["hvg"] = dict(expected=len(want), actual=len(got), duplicates=len(got) - len(set(got)),
                         missing=sorted(target - set(got)), unexpected=sorted(set(got) - target),
                         unequal_positions=sum(a != b for a, b in zip(want, got)) + abs(len(want) - len(got)),
                         expected_lf_sha256=hashlib.sha256(("\n".join(want) + "\n").encode()).hexdigest())
    # Diagnostic alternatives show that the control distinguishes both choices.
    # Remove all-zero columns before the pooled fit to avoid repeated zero bin edges.
    pooled = selected(expected[:, x.getnnz(axis=0) > 0], None)
    expected.X = counts
    controls = dict(pooled_expressed_only_overlap=len(target.intersection(pooled)))
    report["controls"] = controls
    try:
        raw = selected(expected, "Source")
    except ValueError as exc:
        # Discrete count means can produce repeated percentile edges. Record any
        # such rejection of the raw diagnostic without changing the target fit.
        if "Bin edges must be unique" not in str(exc):
            raise
        controls["raw_counts_source_error"] = str(exc)
    else:
        controls["raw_counts_source_overlap"] = len(target.intersection(raw))
    compare_genes(genes, table, report)
    require(len(target) == 6000 and controls["pooled_expressed_only_overlap"] < 6000
            and controls.get("raw_counts_source_overlap", 0) < 6000, "Non-discriminating HVG control")
    require(got == want, "HVG identities or order differ")
    for key in ("X", "raw"):
        check = report[key]
        require(check["unequal_values"] == 0 and check["nnz"] == check["expected_nnz"], key + " differs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "verify"))
    parser.add_argument("tmp", type=Path)
    parser.add_argument("result", type=Path, nargs="?")
    args = parser.parse_args()
    if (args.stage == "verify") != (args.result is not None):
        parser.error("Only verify takes a required RESULTDIR")
    require(sc.__version__ == "1.9.3", "Use Scanpy 1.9.3 for this control")
    pins = sources(args.tmp)
    if args.stage == "prepare":
        prepare(args.tmp)
        return
    dest = args.tmp / "comparison.json"
    require(not dest.exists(), "Refusing to replace comparison.json")
    report = dict(status="FAIL", sources=pins, verifier_sha256=sha(Path(__file__)),
                  scope="Independent spatialLIBD sections 151673 and 151674, no P021 cohort",
                  reference=dict(batch_key="Source", **HVG),
                  versions=dict(python=platform.python_version(), scanpy=sc.__version__,
                                anndata=ad.__version__, h5py=h5py.__version__, numpy=np.__version__,
                                pandas=pd.__version__, scipy=scipy.__version__))
    try:
        verify(args.tmp, args.result, report)
        report["status"] = "PASS"
    except Exception as exc:
        report["error"] = str(exc)
        raise
    finally:
        with dest.open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")
    print(json.dumps(report["hvg"]))


if __name__ == "__main__":
    main()
