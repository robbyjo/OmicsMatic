"""Run the released cluster caller chromosome by chromosome on the reconstructed whole-blood ranks."""
import argparse
import csv
import gzip
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--whole", required=True, type=Path)
    parser.add_argument("--author-modules", required=True, type=Path)
    parser.add_argument("--deposited", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.author_modules.resolve()))
    from call_clusters import get_clusters_chr
    if scipy.__version__ != "1.10.1":
        parser.error("Use the study's pinned SciPy 1.10.1.")
    coords = pd.read_csv(args.whole / "coordinates.tsv", sep="\t")
    groups = coords.groupby("#chr", sort=False)["gene_id"].size().to_dict()
    total = sum(sum(min(49, n-i-1) for i in range(n)) for n in groups.values())
    published = pd.read_csv(args.deposited / "clusters.tsv", sep="\t").set_index("cluster_id")
    args.out.mkdir(parents=True, exist_ok=False)
    results = []
    counts = []
    for chrom in sorted(groups, key=lambda k: groups[k]):
        started = time.monotonic()
        expression = pd.read_csv(args.whole / chrom / "matrix.tsv.gz", sep="\t", index_col="sample", float_precision="round_trip").T
        expr_info = coords.loc[coords["#chr"] == chrom]
        if expression.index.tolist() != expr_info["gene_id"].tolist():
            raise ValueError("Source coordinate order differs for " + chrom)
        # Empty sign classes have undefined means in the released NumPy code.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Mean of empty slice", category=RuntimeWarning)
            warnings.filterwarnings("ignore", message="invalid value encountered in", category=RuntimeWarning)
            result = get_clusters_chr(int(chrom[3:]), expr_info, expression, total, "Whole_Blood",
                                      min_cluster_size=2, max_cluster_size=50, min_corr_cutoff=0.1,
                                      percent_corr_cutoff=0.7, cutoff_type="pvalue", trim=True)
        result.to_csv(args.out / (chrom + ".tsv"), sep="\t", index=False)
        results.append(result)
        a = set(result.cluster_id)
        b = set(published.loc[published.chr == chrom].index)
        counts.append({"chromosome": chrom, "original_calls": len(a), "deposited_clusters": len(b),
                       "exact_membership_matches": len(a & b), "only_reconstructed": len(a - b),
                       "only_deposited": len(b - a), "elapsed_seconds": round(time.monotonic() - started, 3)})
        print(json.dumps(counts[-1]), flush=True)
    req = pd.concat(results).set_index("cluster_id")
    if not req.index.is_unique or not published.index.is_unique:
        raise ValueError("Duplicate cluster identifiers.")
    matched = req.index.intersection(published.index)
    errors = {}
    for key in ("percent_correlated", "mean_corr", "mean_pos_corr", "mean_neg_corr"):
        x = req.loc[matched, key]
        y = published.loc[matched, key]
        where = x.notna() & y.notna()
        errors[key] = {"finite_pairs": int(where.sum()), "no_source_sign_deposit_zero": int((x.isna() & (y == 0)).sum()),
                       "max_absolute_error": float((x[where] - y[where]).abs().max())}
    summary = {"original_scipy": scipy.__version__, "denominator": total,
               "original_calls": len(req), "deposited": len(published), "matched_memberships": len(matched),
               "source_only": len(req)-len(matched), "deposit_only": len(published)-len(matched),
               "shared_cluster_metrics": errors, "chromosomes": counts}
    (args.out / "ready.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
