"""Build a raw-count H5AD from a P018 export or the public P158 Parse RNA matrix."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix

P158 = {
    "all_genes.csv.gz": "7c708a8760fb32ee09addefc0c46ff9749c2e12492249f7d30382f196117d5b9",
    "cell_metadata.csv.gz": "d5748ee177ee5d592e7950212d40b7e563d85dd2c1a9e4d5ba2374fbd4cd7f8c",
    "count_matrix.mtx.gz": "f2661f42992979cf1e3b3d8c5536fa18c6858d2a9d44aabd4b07bf8adcae9d21",
}


def p018(root):
    source_sha = (root / "source-sha256.txt").read_text().strip()
    if source_sha != "abc400c17bbbc51cf6df7d67eeaa3a5a4dd9f068ca5e54f7ae119c59f3aa3444":
        raise ValueError("Unexpected source RDS checksum")
    raw = lambda f: np.fromfile(root / f, dtype="<i4")
    genes = (root / "genes.txt").read_text().splitlines()
    labels = pd.read_csv(root / "author-labels.tsv", sep="\t", dtype=str, keep_default_na=False)
    matrix = csr_matrix((raw("counts.i32"), raw("features.i32"), raw("indptr.i32")),
                        shape=(len(labels),len(genes)))
    matrix.check_format(full_check=True)
    return matrix, pd.Index(labels["cell_id"]), pd.Index(genes), {
        "query_scope": "All barcodes in the deposited vc_3 Seurat v5 RNA counts layer, transposed exactly as in the second author export.",
        "author_label_columns": list(labels.columns[1:]), "source_rds_bytes": 985869251,
        "source_rds_sha256": source_sha}


def p158(root):
    files = {key: root / ("GSE299740_" + key) for key in P158}
    for key, path in files.items():
        with path.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != P158[key]:
                raise ValueError(f"Input checksum mismatch for {path}")
    genes = pd.read_csv(files["all_genes.csv.gz"], dtype=str, keep_default_na=False)
    cells = pd.read_csv(files["cell_metadata.csv.gz"], dtype={"bc_wells":str})
    with gzip.open(files["count_matrix.mtx.gz"], "rb") as f:
        x = mmread(f).tocsr()
    if x.shape != (len(cells), len(genes)) or np.any(x.data < 0):
        raise ValueError("RNA matrix and metadata differ in dimensions or contain negative entries")
    x.sum_duplicates()
    explicit_zeros = int((x.data == 0).sum())
    x.eliminate_zeros()
    # All ten named biological samples in the GEO loading workbook; omit its separately labeled technical test.
    biological_ids = {"29382_nt","29385_nt","29419_nt","29420_arc","29502_arc","29525_arc",
                      "29533_nt","29545_arc","29548_nt","29558_arc"}
    if set(cells["sample"].unique()) != biological_ids | {"test_1k_"}:
        raise ValueError("P158 sample identifiers differ from the deposited loading sheet")
    is_study = cells["sample"].isin(biological_ids).to_numpy()
    features = x.getnnz(axis=1)
    totals = np.asarray(x.sum(axis=1)).ravel()
    mitochondrial = genes["gene_name"].str.startswith("mt-").to_numpy()
    mt_counts = np.asarray(x[:, mitochondrial].sum(axis=1)).ravel()
    keep = ((features >= 300) & (features <= 10000) & (totals >= 500) & (totals <= 100000)
            & (100 * mt_counts < totals) & is_study)
    query = x[keep, :]
    expressed = query.getnnz(axis=0) >= 20
    source = {"query_scope":"Independent comparison on deposited raw Parse counts. Cell QC uses inclusive gene/UMI bounds and is followed by a gene filter requiring detection in 20 retained cells. The authors' v1.1.1 script used strict bounds, earlier feature filtering and per-sample SCTransform-corrected counts.",
              "input_cells": x.shape[0], "input_genes": x.shape[1], "input_nonzero": int(x.nnz),
              "mitochondrial_features": int(mitochondrial.sum()), "stored_zero_entries_removed":explicit_zeros,
              "deposited_biological_samples": sorted(biological_ids), "technical_test_cells_excluded":int((~is_study).sum()),
              "article_reported_biological_samples":9,
              "sample_scope":"Five NT and five Arc biological identifiers occur in both GEO metadata and the loading sheet. The paper reports five NT and four Arc mice; the omitted biological sample is unspecified.",
              "kept_boundary_barcodes":int((keep & (np.isin(features,[300,10000]) | np.isin(totals,[500,100000]))).sum()),
              "raw_gene_count_matches_metadata":int((features==cells["gene_count"]).sum()),
              "raw_umi_count_matches_metadata":int((totals==cells["tscp_count"]).sum()),
              "retained_genes_if_20_cell_filter_precedes_cell_qc":int((x.getnnz(axis=0)>=20).sum()),
              "retained_cells_per_sample":{str(k):int(v) for k,v in cells.loc[keep,"sample"].value_counts().items()},
              "historical_mapper_ledger_supplied":False}
    return query[:,expressed], pd.Index(cells.loc[keep,"bc_wells"]), pd.Index(genes.loc[expressed,"gene_id"]), source


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("paper", choices=["P018","P158"])
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path, help="new output directory")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    x, cells, genes, summary = (p018 if a.paper=="P018" else p158)(a.data)
    if not cells.is_unique or not genes.is_unique or cells.hasnans or genes.hasnans:
        raise ValueError("Non-unique or missing query cell or gene IDs")
    query = ad.AnnData(X=x,obs=pd.DataFrame(index=cells.rename(None)),var=pd.DataFrame(index=genes.rename(None)))
    target = a.out / "query.h5ad"
    query.write_h5ad(target,compression="lzf")
    with target.open("rb") as f:
        sha = hashlib.file_digest(f,"sha256").hexdigest()
    summary.update(paper=a.paper,query_cells=x.shape[0],query_genes=x.shape[1],nonzero=int(x.nnz),
                   ensembl_features=int(genes.str.startswith("ENSMUSG").sum()),
                   gene_examples=genes[:5].tolist(),query_bytes=target.stat().st_size,query_sha256=sha)
    (a.out / "PREPARATION.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
