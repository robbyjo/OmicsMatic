"""Run the released P234 whole-chromosome Spearman calculation on GTEx v8 Whole Blood."""
import argparse
import csv
import gzip
import hashlib
import importlib
import io
import json
import math
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn


def sha(path):
    result = hashlib.sha256()
    with path.open("rb") as source:
        for part in iter(lambda: source.read(4 << 20), b""):
            result.update(part)
    return result.hexdigest()


def archive_table(path, member):
    with tarfile.open(path, "r:gz") as archive:
        with archive.extractfile(member) as source:
            return pd.read_csv(source, sep="\t")


def genes_from_gtf(path):
    coding = set()
    with gzip.open(path, "rt") as gtf:
        for row in gtf:
            if row.startswith("#"):
                continue
            fields = row.rstrip().split("\t")
            if fields[2] != "gene":
                continue
            attributes = dict(re.findall(r'(\w+) "([^"]+)"', fields[8]))
            if attributes["gene_type"] == "protein_coding":
                coding.add(attributes["gene_id"])
    return coding


def gzip_table(path, write):
    with path.open("xb") as dest, gzip.GzipFile(fileobj=dest, filename="", mode="wb", mtime=0, compresslevel=2) as gz:
        with io.TextIOWrapper(gz, encoding="utf8", newline="") as stream:
            write(stream)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references", type=Path, required=True)
    p.add_argument("--author-modules", type=Path, required=True,
                   help="Directory containing unchanged call_clusters.py and residualize.py from the source revision.")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    versions = dict(scipy=scipy.__version__, numpy=np.__version__, pandas=pd.__version__, sklearn=sklearn.__version__)
    if versions != dict(scipy="1.10.1", numpy="1.24.4", pandas="2.0.3", sklearn="1.3.2"):
        p.error("Use the study's released numerical package versions documented in P234.md.")
    r = args.references
    sys.path.insert(0, str(args.author_modules.resolve()))
    author = importlib.import_module("call_clusters")
    ref = pd.read_csv(r / "Whole_Blood.v8.normalized_expression.bed.gz", sep="\t")
    ids = ref.gene_id
    if not ids.is_unique or list(ref.columns[:4]) != ["#chr", "start", "end", "gene_id"]:
        raise ValueError("Invalid normalized-expression BED schema or identifiers.")
    protein = genes_from_gtf(r / "gencode.v26.annotation.gtf.gz")
    chromosomes = [f"chr{i}" for i in range(1, 23)]
    expression = ref[ids.isin(protein) & ref["#chr"].isin(chromosomes)].copy()
    cov = archive_table(r / "covariates.tar.gz",
                        "GTEx_Analysis_v8_eQTL_covariates/Whole_Blood.v8.covariates.txt")
    cov = cov.set_index(cov.columns[0]).T
    samples = list(cov.index)
    if not cov.index.is_unique or set(samples) != set(expression.columns[4:]):
        raise ValueError("Covariate and expression participant IDs differ.")
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    genes = expression[["#chr", "start", "end", "gene_id"]]
    genes.to_csv(out / "coordinates.tsv", sep="\t", index=False)
    clustered = archive_table(r / "expression_inputs.tar.gz", "expression_inputs/Whole_Blood.v8.cluster_genes.bed")
    clustered["gene"] = clustered["gene_id"].str.split("_e_").str[-1]
    if not clustered.gene.is_unique or not set(clustered.gene).issubset(set(expression.gene_id)):
        raise ValueError("Deposited cluster gene is absent from the full protein-coding universe.")
    cluster_values = clustered.set_index("gene").loc[:, samples]
    residual = pd.DataFrame(author.calculate_residual(expression[samples], cov, center=True),
                            columns=cov.index, index=expression.gene_id)
    if not np.isfinite(residual).all().all():
        raise ValueError("Nonfinite residuals.")
    sub = residual.loc[cluster_values.index].to_numpy()
    normalized = sub / np.linalg.norm(sub, axis=1, keepdims=True)
    reported = cluster_values.to_numpy()
    deposited_agreement = {"values": reported.size,
                           "max_unit_length_residual_abs_error": float(np.max(np.abs(normalized - reported))),
                           "maximum_l2_norm_error_in_deposit": float(np.max(np.abs(np.linalg.norm(reported, axis=1) - 1))),
                           "min_gene_pearson_r": float(np.min(np.sum(normalized * reported, axis=1) / np.linalg.norm(reported, axis=1)))}
    panels = []
    for i, chrom in enumerate(chromosomes, 1):
        group = out / chrom
        group.mkdir()
        selected = genes.loc[genes["#chr"] == chrom, "gene_id"].tolist()
        matrix = residual.loc[selected].T
        matrix.index.name = "sample"
        gzip_table(group / "matrix.tsv.gz", lambda dest: matrix.to_csv(dest, sep="\t", float_format="%.17g"))
        corr, pvalue = author.calculate_chromosome_correlations(i, expression, residual)
        if list(corr.index) != selected or list(corr.columns) != selected or not corr.index.equals(pvalue.index):
            raise ValueError("Order mismatch in original chromosome results.")
        n = len(selected)
        a, b = np.triu_indices(n, k=1)
        rho = corr.to_numpy()[a, b]
        prob = pvalue.to_numpy()[a, b]
        if not (np.isfinite(rho).all() and np.isfinite(prob).all()):
            raise ValueError("Nonfinite original correlation in " + chrom)
        # Stable upper-triangle order, including pairs beyond any window used in clustering.
        np.savez_compressed(group / "original-all-pairs.npz", rho=rho, pvalue=prob, genes=np.asarray(selected))
        width = sum(min(49, n - j - 1) for j in range(n))
        def write_pairs(dest):
            wr = csv.writer(dest, delimiter="\t", lineterminator="\n")
            wr.writerow(["feature_a", "feature_b"])
            for x, y in zip(a[b-a < 50], b[b-a < 50]):
                wr.writerow([selected[x], selected[y]])
        gzip_table(group / "pairs.tsv.gz", write_pairs)
        panels.append({"chromosome": chrom, "genes": n, "all_pairs": len(a), "window_pairs": width,
                       "min_pvalue": float(prob.min()), "max_pvalue": float(prob.max()),
                       "matrix_sha256": sha(group / "matrix.tsv.gz"),
                       "pairs_sha256": sha(group / "pairs.tsv.gz"), "original_sha256": sha(group / "original-all-pairs.npz")})
        print(chrom, n, len(a), width, flush=True)
    metadata = {"versions": versions, "samples": len(samples), "covariates": cov.shape[1],
                "gtex_normalized_gene_rows": len(ref), "gencode_protein_coding_gene_ids": len(protein),
                "protein_coding_autosomal_expressed_genes": len(genes), "deposit_genes_checked": len(clustered),
                "deposited_expression_comparison": deposited_agreement, "all_pairs": sum(c["all_pairs"] for c in panels),
                "author_code_window_denominator": sum(c["window_pairs"] for c in panels),
                "panels": panels, "coordinates_sha256": sha(out / "coordinates.tsv")}
    (out / "ready.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()
