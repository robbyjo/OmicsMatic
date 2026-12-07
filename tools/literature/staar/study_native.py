"""Check the packaged correct-masks output against the authors' R helper on published TOPMed data."""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
import subprocess


def read_table(path):
    with path.open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def main(args):
    rows = defaultdict(list)
    for r in read_table(args.input):
        if int(r["observed_snv_count"]) < 10:
            raise ValueError("Every supplied set needs a certified eligibility bound")
        rows[r["trait"], r["gene"]].append(float(r["pval"]))
    if len(rows) != 13 or sum(map(len, rows.values())) != 17:
        raise ValueError("Unexpected published S5 subset")
    profiles = {}
    for profile in ["source", "paper-wide"]:
        folder = args.native / profile
        if args.run:
            command = ["java", "-jar", str(args.jar), "staar", "correct-masks",
                       "--results", str(args.input), "--eac-lower-bound-column", "observed_snv_count",
                       "--out", str(folder)]
            if profile == "paper-wide":
                command.extend(["--tested-genes", "19388"])
            subprocess.run(command, check=True)
        direct = {(r["trait"], r["gene"]): r for r in read_table(args.original / (profile + ".tsv"))}
        actual = {(r["trait"], r["gene"]): r for r in read_table(folder / "gene-tests.tsv")}
        if len(read_table(folder / "gene-tests.tsv")) != 13 or actual.keys() != direct.keys() or actual.keys() != rows.keys():
            raise ValueError("Gene and trait identifiers disagree")
        errors = []
        significant = defaultdict(int)
        denominators = {}
        for key, r in actual.items():
            published = rows[key]
            original = direct[key]
            if int(r["eligible_mask_rows"]) != len(published) or float(r["minimum_mask_p"]) != min(published):
                raise ValueError("Mask eligibility or unadjusted minimum disagrees")
            if int(r["tested_genes"]) != int(original["tested_genes"]):
                raise ValueError("Outer test multiplicity disagrees")
            if r["significant"].lower() != original["significant"].lower():
                raise ValueError("Strict significance decision disagrees")
            denominators[key[0]] = int(r["tested_genes"])
            significant[key[0]] += r["significant"].lower() == "true"
            for a, b in [("gene_p", "pval"), ("adjusted_p", "p_adjust")]:
                left, right = float(r[a]), float(original[b])
                if not math.isclose(left, right, rel_tol=2e-14, abs_tol=0):
                    raise ValueError("Native and direct R values disagree")
                errors.append(abs(left - right) / right)
        if "lower bound" not in (folder / "WARNINGS.md").read_text().lower():
            raise ValueError("Package did not disclose certified-bound and selection scope")
        profiles[profile] = dict(eligible_mask_rows=17, gene_trait_pairs=len(actual),
            denominators=denominators, decisions_below_0_05=dict(significant), numeric_gene_and_outer_p_checks=len(errors),
            maximum_relative_error_vs_direct_R=max(errors), all_gene_mask_counts_and_minimum_p_exact=True,
            all_threshold_decisions_exact=True, selected_input_warning_present=True)
    receipt = dict(status="PASS", jar_sha256=digest(args.jar), selected_input_sha256=digest(args.input), profiles=profiles,
        scope="Published selected TOPMed Table S5 sets with a certified allele-count lower bound, using the P154 source adjustment or an explicitly supplied 19,388-gene sensitivity denominator.")
    args.out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["input", "original", "native", "jar", "out"]:
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--run", action="store_true", help="Run the JAR in fresh directories before comparing")
    main(p.parse_args())
