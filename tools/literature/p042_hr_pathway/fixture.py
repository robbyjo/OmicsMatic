# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate paired input files in the directory layout consumed by the published R script."""
import csv


def table(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def generate(root):
    root.mkdir(exist_ok=False)
    scores, pairs = [], []
    genes = ["BRCA1", "BRCA2", "ATM", "BARD1", "BRIP1", "CHEK2", "NBN", "PALB2",
             "RAD51", "RAD51B", "RAD51C", "RAD51D", "TP53"]
    for i, gene in enumerate(genes):
        tumor, normal = f"T{i:02}", f"N{i:02}"
        pair = f"{tumor}_{normal}"
        scores.append([tumor, [.20, .20001, .18, .90, .75][i] if i < 5 else .8,
                       ["LumA", "Basal", "Normal", "NA", "Her2", "LumB"][i % 6]])
        segments = f"06_seqz/{pair}.segments.clean.txt"
        table(root / segments, "#CHROM start_pos end_pos majCN minCN",
              [["chr1", 1, 99, 1, 1], ["chr1", 100, 200, 2, 0], ["chr1", 201, 400, 2, 1]])
        files = [f"03_somatic/{pair}.{k}_dv.vcf" for k in ("snv", "ind", "fsn", "tsb", "cnv")]
        files += [f"02_germline/pm/{normal}.pm.panel.fann.rare5.mvaf.rcfi.acmg.omim.ptchange.vcf",
                  f"02_germline/delly/{normal}.delly_germline_ALL.fann.pon1p.pcg.ptchange.vcf",
                  f"02_germline/melt/{normal}.melt.fann.pass.rare1.interx.vcf"]
        pairs.append([tumor, segments, *files])

        def point(symbol, effect="missense_variant", impact="MODERATE", label="Benign", acmg="benign"):
            annotation = ["A", effect, impact, symbol] + [""] * 108 + [label]
            return "CSQ=" + "|".join(annotation) + f";G_ACMG_class={acmg};"

        def sv(kind, a, b, pos):
            key = "POS2" if kind == "BND" else "END"
            return f"CSQ1=A|{a};CSQ2=A|{b};SVTYPE={kind};{key}={pos};"

        def write(j, *calls):
            table(root / files[j], "#CHROM POS ID REF ALT QUAL FILTER INFO",
                  [["chr1", p, ".", "G", "A", 60, status, info] for p, status, info in calls])

        write(0, (100, "PASS", point(gene)), (110, "PASS", point(gene)),
              (115, "PASS", point("ATM", "intron_variant")),
              (112, "FAIL", point("RAD51D")), (116, "PASS", point("CHEK2", "upstream_gene_variant")))
        write(1, (200 if i == 1 else 50, "PASS", point("BRCA1", "splice_region_variant&intron_variant")))
        write(2, (35, "PASS", sv("BND", gene, "NBN", 180 if i in (1, 4) else 210)),
              (150, "PASS", sv("DUP", "BRIP1", "CHEK2", 170)))
        write(3, (130 if i in (4, 9) else 40, "PASS", sv("INV", gene, "TP53", 211)),
              (111, "PASS", sv("DUP", gene, gene, 147)) if i == 4 else (19, "PASS", sv("DEL", gene, gene, 44)))
        write(4, (277, "PASS", f"SYMBOL={gene};GVM=" + ("BIDEL;" if i in (3, 7) else "AMP;")))
        write(5, (150 if i in (5, 6, 8) else 30, "PASS", point("BRCA2", impact="HIGH")),
              (175 if i == 5 else 41, "PASS", point("BRCA1", label="Pathogenic")),
              (151, "PASS", point("ATM", acmg="likely_pathogenic" if i == 10 else "benign")))
        write(6, (104 if i == 6 else 36, "PASS", sv("DEL", "BRCA2", "TP53", 215)),
              (105 if i == 11 else 54, "PASS", sv("BND", gene, "BARD1", 275)))
        write(7, (102 if i == 8 else 25, "PASS", "CSQte=A|exon_variant|HIGH|RAD51C;SVTYPE=INS;"),
              (110, "PASS", "CSQte=A|intron_variant|HIGH|RAD51D;SVTYPE=INS;"))
    table(root / "scores.tsv", "tumor_id prop pam50", scores)
    table(root / "pairs.tsv", "tumor_id segments snv ind fsn tsb cnv pm delly melt", reversed(pairs))


if __name__ == "__main__":
    import sys
    from pathlib import Path
    generate(Path(sys.argv[1]))
