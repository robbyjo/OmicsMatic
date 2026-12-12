"""Compare P234's 883 public clusters with original SciPy results and both documented multiplicity conventions."""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np


def rows(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def summaries(rho, p, paper_denominator, code_denominator):
    return {
        "mean_corr": np.mean(rho),
        "mean_pos_corr": np.mean(rho[rho > 0]) if (rho > 0).any() else np.nan,
        "mean_neg_corr": np.mean(rho[rho < 0]) if (rho < 0).any() else np.nan,
        "paper_fraction": np.mean(p < 0.05 / paper_denominator),
        "code_fraction": np.mean(p < 0.05 / code_denominator),
    }


def compare(records, profile):
    values = {}
    for field, target in [("mean_corr", "mean_corr"), ("mean_pos_corr", "mean_pos_corr"),
                          ("mean_neg_corr", "mean_neg_corr"), ("code_fraction", "percent_correlated"),
                          ("paper_fraction", "percent_correlated")]:
        actual = np.array([r[profile+"_"+field] for r in records])
        deposited = np.array([r["deposited_"+target] for r in records])
        finite = np.isfinite(actual) & np.isfinite(deposited)
        no_sign = np.isnan(actual) & (deposited == 0)
        absent = np.isnan(actual) & np.isnan(deposited)
        err = np.abs(actual[finite] - deposited[finite])
        values[field] = {"comparable": int(finite.sum()), "deposit_zero_for_absent_sign": int(no_sign.sum()),
                         "both_absent": int(absent.sum()), "other_nonfinite": int((~finite & ~no_sign & ~absent).sum()), "max_absolute_error": float(np.max(err)),
                         "within_1e-6": int((err <= 1e-6).sum()), "within_1e-12": int((err <= 1e-12).sum())}
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deposited", required=True, type=Path)
    parser.add_argument("--whole", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    full = json.loads((args.whole / "ready.json").read_text())
    parts = {r["chromosome"]: r for r in full["panels"]}
    members = defaultdict(list)
    for r in rows(args.deposited / "original.tsv"):
        members[r["cluster"]].append(r)
    by_chrom = defaultdict(list)
    for r in rows(args.deposited / "clusters.tsv"):
        by_chrom[r["chr"]].append(r)
    records = []
    pair_count = 0
    maximum_rho_delta = 0.0
    maximum_p_delta = 0.0
    consecutive = 0
    for chrom, source_clusters in by_chrom.items():
        with np.load(args.whole / chrom / "original-all-pairs.npz", allow_pickle=False) as ref:
            ids, rho, prob = ref["genes"], ref["rho"], ref["pvalue"]
        number = len(ids)
        index = {g: i for i, g in enumerate(ids)}
        if len(rho) != math.comb(number, 2) or len(ids) != parts[chrom]["genes"]:
            raise ValueError("Shape mismatch for " + chrom)
        for c in source_clusters:
            name = c["cluster_id"]
            items = members[name]
            key = np.array([sorted([index[r["feature_a"]], index[r["feature_b"]]]) for r in items], dtype=np.int64)
            gene_pos = np.unique(key)
            is_contiguous = gene_pos.max() - gene_pos.min() + 1 == len(gene_pos)
            consecutive += int(is_contiguous)
            i, j = key.T
            packed = number*i - i*(i+1)//2 + j-i-1
            held_rho = np.array([float(r["rho"]) for r in items])
            held_p = np.array([float(r["pvalue"]) for r in items])
            maximum_rho_delta = max(maximum_rho_delta, float(np.max(np.abs(rho[packed] - held_rho))))
            maximum_p_delta = max(maximum_p_delta, float(np.max(np.abs(prob[packed] - held_p))))
            observed = dict(chromosome=chrom, cluster=name, pairs=len(items), contiguous_in_full_gene_order=bool(is_contiguous))
            for field in ["mean_corr", "mean_pos_corr", "mean_neg_corr", "percent_correlated"]:
                observed["deposited_"+field] = float(c[field]) if c[field].strip() else np.nan
            for profile, r, p in [("gtex", rho[packed], prob[packed]), ("released", held_rho, held_p)]:
                result = summaries(r, p, math.comb(number, 2), full["author_code_window_denominator"])
                observed.update({profile+"_"+k: float(v) for k, v in result.items()})
            records.append(observed)
            pair_count += len(items)
    if len(records) != len(members):
        raise ValueError("Missing deposited cluster.")
    args.out.mkdir(parents=True, exist_ok=False)
    with (args.out / "cluster-comparisons.tsv").open("w", newline="") as dest:
        w = csv.DictWriter(dest, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    result = {"clusters": len(records), "within_cluster_pairs": pair_count, "contiguous_clusters_in_full_gene_order": consecutive,
              "input_profile_pair_comparisons": {"max_abs_spearman_rho_difference": maximum_rho_delta,
                                                 "max_abs_two_sided_p_difference": maximum_p_delta},
              "whole_gtex_versus_deposit": compare(records, "gtex"),
              "released_expression_versus_deposit": compare(records, "released")}
    (args.out / "ready.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
