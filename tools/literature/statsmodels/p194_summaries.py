"""Audit the published P194 OLS summaries and prepare a descriptive paired-gene comparison."""
import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from statistics import NormalDist

from p194_study_table import records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = list(records(args.workbook, "S8. Sex-specific DICH"))
    args.out.mkdir()
    bins = Counter()
    strata = Counter()
    pairs = defaultdict(dict)
    examples = {}
    max_normal_p_difference = 0.0
    checks = []
    for row in rows:
        sex, subset, pheno, gene = (row[k] for k in ("sex", "subset", "pheno_id", "gene_symbol"))
        if sex not in ("female", "male") or subset not in ("case", "control"):
            raise ValueError(f"Unexpected stratum {sex}/{subset}")
        strata[f"{sex}/{pheno}/{subset}"] += 1
        nums = re.fullmatch(r"(\S+) \[(\S+), (\S+)\]", row["beta_90ci_fmt"])
        if not nums:
            raise ValueError(f"Unrecognized coefficient or interval in {row}")
        beta, lower, upper = map(float, nums.groups())
        ptext = row["pval_1sided_fmt"]
        if not ptext:
            if (lower, beta, upper) != (0, 0, 0):
                raise ValueError("Unexpected nonzero interval without a reported p-value")
            bins["missing_p_zero_interval"] += 1
            continue
        p = float(ptext)
        if not (math.isfinite(beta) and lower <= beta <= upper and 0 <= p <= 1 and upper > lower):
            raise ValueError("Invalid published summary")
        bins["available"] += 1
        if p == .5:
            bins["p_rounded_to_one_half"] += 1
        elif (beta < 0 if subset == "case" else beta > 0) == (p < .5):
            bins["reported_direction_matches"] += 1
        significant_interval = upper < 0 if subset == "case" else lower > 0
        if significant_interval == (p < .05):
            bins["nominal_decision_matches_interval"] += 1
        if p < .05:
            bins["nominal"] += 1
        # This is a large-sample diagnostic only. Table S8 reports neither SE nor residual df.
        implied_se = (upper - lower) / (2 * NormalDist().inv_cdf(.95))
        directed_z = beta / implied_se * (1 if subset == "case" else -1)
        approximate_p = math.erfc(-directed_z / math.sqrt(2)) / 2
        max_normal_p_difference = max(max_normal_p_difference, abs(p - approximate_p))
        checks.append([sex, pheno, subset, gene, row["gene_set_family"], beta, lower, upper,
                       p, approximate_p, significant_interval])
        if gene == "ANGPTL3" and subset == "control" and pheno == "cad":
            examples[sex] = [beta, lower, upper, p]
        if gene.endswith("_genes"):
            bins["pooled_gene_sets_excluded_from_secondary"] += 1
            continue
        key = (pheno, subset, row["csq_subset"], row["max_maf"], gene)
        if sex in pairs[key]:
            if pairs[key][sex] != (beta, lower, upper, p):
                raise ValueError(f"Duplicate sources disagree for {key} {sex}")
            bins["duplicate_single_gene_rows_collapsed"] += 1
        pairs[key][sex] = (beta, lower, upper, p)
    # Reference values are the numbers printed in the Results paragraph beside Figure 4.
    expected = {"male": [.145, .0500, .239, .00597], "female": [-.00319, -.0852, .0788, .526]}
    if examples != expected:
        raise ValueError(f"Sex-specific ANGPTL3 results differ from the article: {examples}")
    with (args.out / "directed-tests.tsv").open("w", newline="") as h:
        writer = csv.writer(h, delimiter="\t", lineterminator="\n")
        writer.writerow(["sex", "trait", "stratum", "gene", "family", "beta", "lower90", "upper90",
                         "reported_one_sided_p", "approx_normal_p_from_rounded_ci", "ci_passes"])
        writer.writerows(checks)
    groups = Counter()
    with (args.out / "paired.tsv").open("w", newline="") as h:
        writer = csv.writer(h, delimiter="\t", lineterminator="\n")
        writer.writerow(["model", "gene", "female_beta", "male_beta", "difference"])
        for (pheno, subset, _, _, gene), values in sorted(pairs.items()):
            if set(values) == {"female", "male"}:
                label = pheno + "_" + subset
                female, male = values["female"][0], values["male"][0]
                writer.writerow([label, gene, female, male, male - female])
                groups[label] += 1
            else:
                bins["single_gene_keys_with_one_estimable_sex"] += 1
    with (args.out / "paired.tsv").open() as src, (args.out / "paired-model-input.tsv").open("w", newline="") as dest:
        reader = csv.DictReader(src, delimiter="\t")
        writer = csv.DictWriter(dest, reader.fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(row for row in reader if groups[row["model"]] > 1)
    report = {"paper": "P194", "secondary_groups_without_residual_df": [g for g in groups if groups[g] < 2], "sheet": "S8. Sex-specific DICH", "rows": len(rows),
              "workbook_sha256": hashlib.sha256(args.workbook.read_bytes()).hexdigest(),
              "counts": dict(sorted(bins.items())), "strata": dict(sorted(strata.items())),
              "article_angptl3_cad_controls_beta_lower90_upper90_one_sided_p": examples,
              "max_abs_large_sample_p_difference_from_rounded_interval": max_normal_p_difference,
              "paired_secondary_gene_counts": dict(sorted(groups.items()))}
    (args.out / "audit.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
