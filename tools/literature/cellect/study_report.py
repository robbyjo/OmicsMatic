"""Collect public CELLECT study qualification from the independent source, chromosome and paper comparisons."""
import argparse
import json
from pathlib import Path

from study_gwas import digest


def load(path):
    return json.loads(path.read_text())


def collect(work, qualified, scoring_jar, final_jar, destination):
    cohorts = {}
    for name in ("KOBS", "CRYO", "RYSA"):
        matrix = load(work/"prepared"/(name+".crosswalk.json"))
        result = load(qualified/(name+".comparison.json"))
        fit_rows = load(qualified/(name+".private.json"))
        if {r["annotation"] for r in fit_rows} != set(matrix["cell_types"]):
            raise ValueError("Original scientific fit and measured label axes differ")
        result["original_against_publication"]["deposited_labels_significant_at_padj_0_05"] = sum(
            row["original"]["padj"] < 0.05 for row in fit_rows)
        ld = load(qualified/(name+".ld.json"))
        if set(matrix["cell_types"]) != set(result["original_against_publication"]["matched_labels"]) | set(
                result["original_against_publication"]["unmatched_deposited_labels"]):
            raise ValueError("Specificity and comparison axes differ")
        expected = 22 * 3 * (1+len(matrix["cell_types"]))
        if (ld["autosomes"] != 22 or ld["exact_ld_files"] != expected or
                ld["ordered_regression_labels"] != len(matrix["cell_types"])):
            raise ValueError("Incomplete component and regression comparison")
        result["mapping"] = matrix
        result["original_packaged_ld_products"] = {
            "exact_files_after_decompression": ld["exact_ld_files"], "autosomes": ld["autosomes"],
            "ordered_regression_labels": ld["ordered_regression_labels"],
            "exact_raw_regression_numeric_fields": ld["exact_regression_numeric_fields"]}
        cohorts[name] = result
    report = {
        "paper": "P192", "trait": "WHRadjBMI", "autosomes": 22, "upstream": "CELLECT 1.3.0",
        "release_commit": "01fbc33df0be0ea2d2a7ca04f5ce470a6de33931", "scheduler": "Snakemake 5.4.5",
        "specificity": "Reconstructed from observed counts with upstream CELLEX 1.2.2 default float32.",
        "ld_score_package_sha256": digest(scoring_jar), "prioritize_package_sha256": digest(final_jar),
        "observed_gwas": load(work/"prepared/pulit/summary.json"),
        "scope": {"KOBS": "8 public donors, same 11 submitted labels as Table S1.",
                  "CRYO": "16 public donor labels and 16 submitted cell types; manuscript used 15 donors and 11 types.",
                  "RYSA": "68 public donors and 13 submitted labels; 14 distinct study-table names.",
                  "MASLD": "Skipped; exact genome-wide historical summary file unresolved.",
                  "T2D": "Skipped; Pan-UK-Biobank phenotype key and ancestry column unresolved."},
        "cohorts": cohorts}
    destination.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "qualified", "scoring-jar", "final-jar", "destination"):
        parser.add_argument("--" + name, type=Path, required=True)
    collect(**vars(parser.parse_args()))
