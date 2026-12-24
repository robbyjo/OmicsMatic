# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic genotypes and matched P191 scoring and calibration inputs, no study records."""
import csv
import random
from pathlib import Path

TRAITS = ("asthma", "ckd", "coronary_heart_disease", "hypercholesterolemia",
          "breast_cancer", "prostate_cancer")
MODES = ("mt", "vds-gt", "vds-local")


def generate(root: Path):
    root.mkdir()
    rng = random.Random(510221)
    people = [f"{n:05}" for n in range(512)]
    with (root / "roster.tsv").open("x", encoding="utf8", newline="") as f:
        t = csv.writer(f, delimiter="\t", lineterminator="\n")
        t.writerow(["person_id", "sex_at_birth", *(f"PC{n}" for n in range(1, 16)), *TRAITS])
        for i, key in enumerate(reversed(people)):
            t.writerow([key, ("Female", "Male")[i % 2], *(rng.gauss(0, 0.2) for _ in range(15)),
                        *(int(rng.random() < 0.21) for _ in TRAITS)])
    # The first five sites exercise multiple ALTs, mismatched alleles and multiple rows per locus.
    sites = [(11, "A", "C,G"), (12, "T", "A,C"), (13, "G", "C"),
             (14, "A", "C"), (14, "A", "G"), (15, "T", "TA"), (16, "TC", "T")]
    sites += [(k, "C", "A") for k in range(17, 81)]
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    with (root / "calls.vcf").open("x", encoding="utf8", newline="") as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        t = csv.writer(f, delimiter="\t", lineterminator="\n")
        t.writerow([*columns, *people])
        for pos, ref, alt in sites:
            gt = ["0/0", "0/1", "1/1", "1|0", "./."]
            if pos == 11:
                gt = ["0/0", "0/2", "2/2", "2|0", "./."]  # compressed LA = [0,2]
            if pos == 12:
                gt += ["0/2", "1/2", "2|2"]
            calls = [gt[i % len(gt)] if i < 8 else rng.choice(gt) for i in range(len(people))]
            t.writerow(["chr1",pos,".",ref,alt,".","PASS",".","GT",*calls])
    for j, trait in enumerate(TRAITS):
        with (root / (trait + "_weights.csv")).open("x", encoding="utf8", newline="") as f:
            t = csv.writer(f, lineterminator="\n")
            t.writerow(["variant_id", "weight", "contig", "position", "effect_allele", "noneffect_allele"])
            weights = {11: ("C", "A"), 12: ("T", "C"), 13: ("T", "G"), 14: ("C", "A"),
                       15: ("TA", "T"), 16: ("TC", "T"), 99: ("A", "G")}
            for k in range(17, 81):
                weights[k] = ("C", "A") if (k+j) % 3 else ("A", "C")
            for k, pair in weights.items():
                effect = pair[::-1] if j % 2 and k < 17 else pair
                w = 0.0 if k == 20 else round(rng.uniform(-0.4, 0.4), 8)
                t.writerow([f"v{k}", w, "chr1", k, *effect])


if __name__ == "__main__":
    import sys
    generate(Path(sys.argv[1]))
