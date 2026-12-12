"""Extract the deposited P234 clustered-gene expression and its independent Spearman summaries."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import tarfile
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import spearmanr


def sha(path):
    with path.open("rb") as source:
        h = hashlib.sha256()
        for part in iter(lambda: source.read(4 << 20), b""):
            h.update(part)
        return h.hexdigest()


def archive_rows(path, member):
    with tarfile.open(path, "r:gz") as archive:
        record = archive.getmember(member)
        if not record.isfile():
            raise ValueError("Expected an ordinary source table: " + member)
        with archive.extractfile(record) as source:
            reader = csv.reader(io.TextIOWrapper(source, encoding="utf8"), delimiter="\t")
            return next(reader), list(reader)


def writer(stream):
    return csv.writer(stream, delimiter="\t", lineterminator="\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if scipy.__version__ != "1.10.1":
        p.error("Use SciPy 1.10.1 from the released study environment.")
    base = args.references
    out = args.out
    h, rows = archive_rows(base / "clusters.tar.gz", "clusters/Whole_Blood.clusters.txt")
    clusters = [dict(zip(h, r)) for r in rows]
    h, rows = archive_rows(base / "expression_inputs.tar.gz",
                           "expression_inputs/Whole_Blood.v8.cluster_genes.bed")
    samples = h[4:]
    if h[:4] != ["#chr", "start", "end", "gene_id"] or len(samples) != len(set(samples)):
        raise ValueError("Unexpected expression header or duplicate samples.")
    genes = [r[3].split("_e_")[1] for r in rows]
    index = {g: i for i, g in enumerate(genes)}
    clusters_by_gene = {r[3].split("_e_")[1]: r[3].split("_e_")[0] for r in rows}
    if len(genes) != len(index) or not all(len(r) == len(h) for r in rows):
        raise ValueError("Duplicate genes or inconsistent expression row width.")
    if set(index) != {g for c in clusters for g in c["cluster_id"].split("_")}:
        raise ValueError("Cluster and expression identifiers disagree.")
    values = np.array([r[4:] for r in rows], dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Missing or nonfinite gene-expression measurement.")
    out.mkdir(parents=True, exist_ok=False)
    with gzip.open(out / "matrix.tsv.gz", "wt", newline="") as f:
        w = writer(f)
        w.writerow(["sample", *genes])
        for sample, row in zip(samples, zip(*(r[4:] for r in rows))):
            w.writerow([sample, *row])
    with (out / "clusters.tsv").open("w", newline="") as f:
        w = writer(f)
        w.writerow(clusters[0].keys())
        w.writerows(c.values() for c in clusters)
    with (out / "pairs.tsv").open("w", newline="") as pairs, (out / "original.tsv").open("w", newline="") as original:
        pw, ow = writer(pairs), writer(original)
        pw.writerow(["feature_a", "feature_b"])
        ow.writerow(["feature_a", "feature_b", "rho", "pvalue", "chromosome", "cluster"])
        count = 0
        for c in clusters:
            cgenes = c["cluster_id"].split("_")
            if len(cgenes) != int(c["num_genes"]) or any(clusters_by_gene[g] != c["cluster_id"] for g in cgenes):
                raise ValueError("Invalid membership in " + c["cluster_id"])
            for a, b in itertools.combinations(cgenes, 2):
                result = spearmanr(values[index[a]], values[index[b]], alternative="two-sided")
                if not np.isfinite([result.statistic, result.pvalue]).all():
                    raise ValueError("Unexpected missing correlation for " + a + " and " + b)
                pw.writerow([a, b])
                ow.writerow([a, b, repr(float(result.statistic)), repr(float(result.pvalue)), c["chr"], c["cluster_id"]])
                count += 1
    result = {"tissue": "Whole Blood", "scipy": scipy.__version__, "samples": len(samples), "genes": len(genes),
              "clusters": len(clusters), "pairs": count, "inputs": {f: sha(base / f) for f in ["clusters.tar.gz", "expression_inputs.tar.gz"]},
              "output_sha256": {f: sha(out / f) for f in ("matrix.tsv.gz", "pairs.tsv", "original.tsv", "clusters.tsv")}}
    (out / "ready.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
