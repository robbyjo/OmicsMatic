"""Prepare the six public P062 hippocampal libraries for SysVI using Scanpy 1.10.4."""
import argparse
import gc
from importlib.metadata import version
import gzip
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io, sparse


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def values(matrix):
    return np.asarray(matrix).reshape(-1)


def load_libraries(root, receipt):
    parts = []
    genes = None
    observations = []
    counts = {}
    for accession in sorted({row["accession"] for row in receipt["files"]}):
        entries = [row for row in receipt["files"] if row["accession"] == accession]
        files = {}
        for row in entries:
            path = root / row["filename"]
            if digest(path) != row["sha256"]:
                raise ValueError(f"Checksum mismatch for {path.name}")
            files[path.name.split("_")[-1].split(".")[0]] = path
        fg = pd.read_csv(files["features"], sep="\t", header=None, names=["id", "symbol", "modality"])
        if genes is None:
            genes = fg
        elif not genes.equals(fg):
            raise ValueError("Discovery library feature order differs")
        barcodes = pd.read_csv(files["barcodes"], sep="\t", header=None)[0].astype(str)
        with gzip.open(files["matrix"], "rb") as stream:
            x = io.mmread(stream).T.tocsr().astype(np.float32)
        if x.shape != (len(barcodes), len(genes)) or not barcodes.is_unique:
            raise ValueError(f"Discovery library dimensions or identifiers differ in {accession}")
        ids = [accession + ":" + barcode for barcode in barcodes]
        observations.append(pd.DataFrame({"library": accession, "condition": entries[0]["group"]}, index=ids))
        parts.append(x)
        counts[accession] = len(barcodes)
    if not genes.id.is_unique:
        raise ValueError("Expected unique feature identifiers")
    var = genes.set_index("id")
    data = ad.AnnData(sparse.vstack(parts, format="csr"), obs=pd.concat(observations), var=var)
    return data, counts


def quality(data, counts):
    data.var["mt"] = data.var["symbol"].str.lower().str.startswith("mt-")
    gene_mask = values(data.X.getnnz(axis=0)) >= 3
    data = data[:, gene_mask].copy()
    detected = values(data.X.getnnz(axis=1))
    total = values(data.X.sum(axis=1))
    mito = values(data[:, data.var.mt.to_numpy()].X.sum(axis=1))
    data = data[(detected >= 200) & (detected <= 8000) & (mito <= 0.05 * total)].copy()
    stages = {}
    pieces = []
    for lib in counts:
        sample = data[data.obs.library == lib].copy()
        sample = sample[:, sample.X.getnnz(axis=0) > 0].copy()
        print("Scrublet", lib, sample.shape, flush=True)
        sc.pp.scrublet(sample, random_state=0)
        predicted = sample.obs["predicted_doublet"]
        if predicted.isna().any():
            raise ValueError(f"Scrublet omitted predictions in {lib}")
        ids = sample.obs_names[~predicted.to_numpy()].tolist()
        stages[lib] = dict(deposited=counts[lib], qc_cells=sample.n_obs, predicted_doublets=int(predicted.sum()),
                           singlets=len(ids), scrublet_threshold=float(sample.uns["scrublet"]["threshold"]))
        pieces.extend(ids)
    data = data[pieces].copy()
    data = data[:, data.X.getnnz(axis=0) > 0].copy()
    return data, stages


def select_ids(obs, n):
    roster = []
    for _, group in obs.groupby("library", observed=True, sort=True):
        if len(group) < n:
            raise ValueError("Fewer eligible nuclei than requested in a library")
        order = sorted(group.index, key=lambda s: hashlib.sha256(s.encode()).digest())
        roster.extend(order[:n])
    return roster


def prepare(data, name, per_lib, out):
    match = data.X.getnnz(axis=0) > 0
    data = data[:, match].copy()
    print("Choosing features", name, data.shape, flush=True)
    sc.experimental.pp.highly_variable_genes(data, flavor="pearson_residuals", n_top_genes=3000)
    hv = data.var["highly_variable"].to_numpy()
    if hv.sum() != 3000:
        raise ValueError(f"Expected 3,000 HVGs for {name}, observed {hv.sum()}")
    x = data[:, hv].X.tocsr().astype(np.float64)
    cell_totals = values(data.X.astype(np.float64).sum(axis=1))
    other = cell_totals - values(x.sum(axis=1))
    # Pool genes outside the HVG set into one extra column. This preserves every target
    # gene sum, every full-library cell sum, grand total and clipping threshold for Scanpy.
    counts = sparse.hstack([x, sparse.csr_matrix(other[:, None])], format="csr")
    normalized = ad.AnnData(counts)
    sc.experimental.pp.normalize_pearson_residuals(normalized)
    y = normalized.X[:, :-1].astype(np.float32)
    del normalized, counts
    gene_totals = values(x.sum(axis=0))
    total = cell_totals.sum()
    max_abs = 0.0
    for start in range(0, data.n_obs, 256):
        block = slice(start, start + 256)
        mu = cell_totals[block, None] * gene_totals[None, :] / total
        expected = np.clip((x[block].toarray() - mu) / np.sqrt(mu + mu**2 / 100),
                           -np.sqrt(data.n_obs), np.sqrt(data.n_obs))
        max_abs = max(max_abs, float(np.max(np.abs(expected.astype(np.float32) - y[block]))))
    if max_abs > 1e-5 or not np.isfinite(y).all():
        raise ValueError(f"Pearson residual validation failed for {name}: {max_abs}")
    a = ad.AnnData(y, obs=data.obs.copy(), var=data.var.loc[hv].copy())
    ids = select_ids(a.obs, per_lib)
    a.obs["training"] = a.obs_names.isin(ids)
    a.write_h5ad(out / f"{name}-all.h5ad", compression="gzip", compression_opts=1)
    a[ids].copy().write_h5ad(out / f"{name}-train.h5ad", compression="gzip", compression_opts=1)
    roster = "\n".join(ids) + "\n"
    res = dict(cells=a.n_obs, genes=a.n_vars, training_cells=len(ids), held_out_cells=a.n_obs-len(ids),
               retained_by_library={str(k): int(v) for k,v in a.obs.library.value_counts().sort_index().items()},
               training_per_library=per_lib, training_roster_sha256=hashlib.sha256(roster.encode()).hexdigest(),
               gene_roster_sha256=hashlib.sha256(("\n".join(a.var_names)+"\n").encode()).hexdigest(),
               residual_values_checked=int(y.size), max_float32_residual_difference=max_abs,
               residual_min=float(y.min()), residual_max=float(y.max()),
               full_h5ad_sha256=digest(out / f"{name}-all.h5ad"), train_h5ad_sha256=digest(out / f"{name}-train.h5ad"))
    del a, y, data
    gc.collect()
    return res


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--reference-receipt", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--all-train-per-library", default=512, type=int)
    parser.add_argument("--neuronal-train-per-library", default=128, type=int)
    args = parser.parse_args()
    if sc.__version__ != "1.10.4":
        raise ValueError("This P062 reconstruction uses Scanpy 1.10.4")
    args.out.mkdir(parents=True, exist_ok=False)
    receipt = json.loads(args.reference_receipt.read_bytes())
    raw, counts = load_libraries(args.source, receipt)
    data, qc = quality(raw, counts)
    del raw
    gc.collect()

    def expression(symbol):
        match = data.var.symbol == symbol
        if match.sum() != 1:
            raise ValueError(f"Expected exactly one feature for {symbol}")
        return values(data[:, match.to_numpy()].X.toarray())
    enriched = (expression("Slc17a7") >= 2) & (expression("Gad1") == 0) & (expression("Gad2") == 0)
    record = dict(paper="P062", data_source="GSE292137", scanpy_version=sc.__version__,
                  preprocessing_versions={k: version(k) for k in ("scanpy", "pynndescent", "numpy", "scipy", "scikit-learn", "anndata", "numba")},
                  gene_filter="Detected in at least 3 deposited nuclei before cell QC",
                  cell_filter="200 to 8000 detected genes; at most 5% mitochondrial UMIs",
                  doublet_filter="Independent default Scanpy Scrublet per library, random_state 0",
                  libraries=qc, retained_total=data.n_obs, raw_total=sum(counts.values()))
    record["all_types"] = prepare(data, "all-types", args.all_train_per_library, args.out)
    record["glutamatergic_enriched"] = prepare(data[enriched].copy(), "glutamatergic", args.neuronal_train_per_library, args.out)
    (args.out / "preparation.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
