#!/usr/bin/env python3
# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Wilcox et al. (PMID 40073867) GWAS Catalog deposits, Table 2 and ST 1–7."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from contextlib import closing
from pathlib import Path


# PMC12081281.1 and GWAS Catalog originals. Byte count, SHA-256, EBI MD5.
PINS = {
    "PMC12081281.1.xml": (155935, "ace39c3352eb94b8e0d91df641e22597a4b777f13652b6e39422f1afb238a876", None),
    "mmc1.pdf": (12378801, "e31177ca51340cf08181d2c3723ab13b86548a79419c0b1dbd107ffbfe052397", None),
    "mmc2.xlsx": (105537, "6f3283322cb9b9e96555859cf9225478ff77f2701d3741f717ef89ddf9ee80a1", None),
    "mmc3.pdf": (14281635, "51b86e43dde118593d4c06e56e62ea92f19d2e1e1d1af7c11d96906a5249e212", None),
    "GCST90503274.tsv": (502587, "f2b8fe6f2e82ca0c8e0c0e804a9ef449c699707363b4d8a2d9a8a268c839c1c1", "de3c9740586ad8050d8926d8f76177bd"),
    "GCST90503274.tsv-meta.yaml": (960, "4f2e201242b554790ffa36963fcf62c5a563999b3ebfee6073d98aeaec5e7835", "e67d129697a98a0a9836fb679de8f04e"),
    "GCST90503275.tsv": (496575, "2cc396061c32bf51fdec87930ca06b4ee54602db6433f7d7baadd756f707e912", "c1388433bcac1b3bd0eaebc185bdef52"),
    "GCST90503275.tsv-meta.yaml": (954, "41993e8ae8976e60fd95d6125abe9e404aac365d662bf2c349efaaf8d4d5e3e6", "2f6474c107164956c55ed13e90c7302d"),
    "GCST90503276.tsv": (498865, "e32d82890a2ae6d69b3534c57f3800ad4ca5f21cf477c51f1042f418e8d44236", "a28ea914488bd7218d35b34531ef4b53"),
    "GCST90503276.tsv-meta.yaml": (950, "36891c2960149217d7256ff8110ae1db0b60114273b3170b335c5ca0153d50ec", "1e379fdaf0cbe83c33aeffe07cd02390"),
    "GCST90503277.tsv": (502249, "500e72da4858f9ed64673c57601c20b48fe6faeb9a3ca20c99b9af0703f7a63a", "1986547fcc519216f6dad51b5877b735"),
    "GCST90503277.tsv-meta.yaml": (960, "1d6f995ef0e394dfb2ef29c505d7fbefa3c975334160ca6ec46f630907cd2afc", "fe506e7591432d4d872a9f005f4027be"),
    "GCST90503278.tsv": (499765, "1bf09bef0977b7b76e0347768097f0b42afda92434b99c77cf2d5f23df7de1c0", "d08395126c7d018bfd49d66c0a17fa96"),
    "GCST90503278.tsv-meta.yaml": (956, "1706b81dd6b53aa34caeae09b69e5d5c8ca7768015c2e019fcc0b0a348b4dc6a", "8f88f2da909e4dc0b9f16b233e1f132d"),
    "GCST90503279.tsv": (501145, "0f69d0eb4889384368443e8cd53d3cf88dfca7d14db20901751d44a52de64323", "b8be8b8de72c7928a318633124aef47b"),
    "GCST90503279.tsv-meta.yaml": (957, "dab2dd707031f8d1615a18ecfdabe3ef4142cba4ada8dc983b238204084cc2c7", "f91f2e7ec3dc2bdb1a8261f655505e35"),
    "GCST90503280.tsv": (495254, "e6cedf8574de010e0b99b17f19b908890f3ab0d262dbcfba255749483f5b863e", "f54ef214d6849f5fb124c3af7e6dd1b3"),
    "GCST90503280.tsv-meta.yaml": (961, "03b66f3562da7b3c0882d56cc7ea79e761cea4321c240a745c8bdb1ed15dc881", "a08465156e1105e45032d8b55f12f0cd"),
}
# Accession, Table 2 row, worksheet, Catalog trait.
STUDIES = (
    ("GCST90503274", "Pancreatic", "ST 1. Pancreatic Cancer", "Pancreatic cancer"),
    ("GCST90503275", "Endometrial", "ST 2. Endometrial Cancer", "Endometrial cancer"),
    ("GCST90503276", "Ovarian", "ST 3. Ovarian Cancer", "Ovarian cancer"),
    ("GCST90503277", "Esophagus", "ST 4. Oesophagus Cancer", "Esophageal cancer"),
    ("GCST90503278", "Kidney", "ST 5. Kidney Cancer", "Kidney cancer"),
    ("GCST90503279", "Bladder", "ST 6. Bladder Cancer", "Bladder cancer"),
    ("GCST90503280", "Malignant melanoma", "ST 7. Malignant Melanoma", "Malignant melanoma"),
)
CUTOFFS = (0.001, 0.0001, 0.0000025)
RAW_HEADER = ("STUDY", "Gene", "Z_score", "pval")
COMPARISON_HEADER = (
    "STUDY", "Gene", "sheet", "row", "workbook_Z_score", "workbook_pval",
    "catalog_Z_score", "catalog_pval", "selection", "equal_Z_score", "equal_pval",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def references(refs):
    data = {}
    for name, (size, sha256, md5) in PINS.items():
        raw = (refs / name).read_bytes()
        require(len(raw) == size and hashlib.sha256(raw).hexdigest() == sha256,
                f"{name} size or SHA-256 mismatch. Restore the pinned original.")
        if md5:
            require(hashlib.md5(raw, usedforsecurity=False).hexdigest() == md5,
                    f"{name} EBI MD5 mismatch. Restore the pinned original.")
        if not name.endswith(".pdf"):  # Provenance only. Table 2 is in the XML.
            data[name] = raw
    return data


def catalog(data, accession, trait):
    name = accession + ".tsv"
    meta = data[name + "-meta.yaml"].decode("utf-8").splitlines()
    for line in (f"gwas_id: {accession}", f"data_file_name: {name}",
                 f"data_file_md5sum: {PINS[name][2]}", f"  - {trait} (Gene-based burden)"):
        require(line in meta, f"{name} metadata missing {line!r}")
    reader = csv.reader(io.StringIO(data[name].decode("utf-8")), delimiter="\t")
    require(tuple(next(reader, ())) == RAW_HEADER[1:], f"{name} unexpected header")
    result = {}
    for gene, z, p in reader:
        require(gene and gene not in result and math.isfinite(float(z)) and 0 <= float(p) <= 1,
                f"{name} invalid or duplicate row {reader.line_num}")
        result[gene] = (z, p)  # Preserve original text, including zero and scientific notation.
    return result


def published(sheet):
    # ST 7 has one fewer title row. Select the two Wald columns, never the Firth p-value.
    rows = iter(sheet.values)
    header = next((line for line, row in enumerate(rows, 1) if
                   row[0] == "Gene" and row[6] == "Wald test"), None)
    require(header and next(rows)[6:8] == ("Z-score", "P-value"),
            f"{sheet.title} missing Wald header")
    result = {}
    for line, row in enumerate(rows, header + 2):
        gene, z, p = row[0], row[6], row[7]
        require(isinstance(gene, str) and gene and gene not in result and
                math.isfinite(z) and 0 <= p < CUTOFFS[0], f"{sheet.title} invalid row {line}")
        result[gene] = (line, z, p)
    return result


def compare(accession, sheet, raw, table_row):
    book = published(sheet)
    selected = {gene for gene, (_, p) in raw.items() if float(p) < CUTOFFS[0]}
    require(book.keys() <= raw.keys(), f"{sheet.title} workbook gene missing from full catalog")
    rows = []
    counts = Counter(both=0, catalog_only=0, workbook_only=0)
    for gene in sorted(selected | book.keys()):
        z, p = raw[gene]
        line, wz, wp = book.get(gene, ("", "", ""))
        selection = ("catalog_only" if gene not in book else
                     "workbook_only" if gene not in selected else "both")
        counts[selection] += 1
        eq_z = eq_p = ""
        if gene in book:
            eq_z, eq_p = int(float(z) == wz), int(float(p) == wp)
            counts["equal_Z_score"] += eq_z
            counts["equal_pval"] += eq_p
            counts["both_values_equal"] += eq_z * eq_p
        rows.append((accession, gene, sheet.title, line, wz, wp, z, p, selection, eq_z, eq_p))

    raw_counts = [sum(float(p) < t for _, p in raw.values()) for t in CUTOFFS]
    reported = list(map(int, table_row[1:4]))
    hits = {g for g, (_, p) in raw.items() if float(p) < CUTOFFS[-1]}
    printed = set(table_row[4].split(", "))
    counts.update({"catalog_rows": len(raw), "workbook_rows": len(book),
                   "catalog_below_0.001": len(selected), "comparison_rows": len(rows)})
    summary = {
        "sheet": sheet.title, "counts": dict(counts),
        "catalog_counts": raw_counts, "table2_counts": reported,
        "counts_equal": raw_counts == reported,
        "catalog_only_exome_wide": sorted(hits - printed),
        "table2_only_exome_wide": sorted(printed - hits),
        "catalog_zero_p": {g: z for g, (z, p) in raw.items() if float(p) == 0},
    }
    return rows, summary


def audit(data):
    from openpyxl import load_workbook

    article = ET.fromstring(data["PMC12081281.1.xml"])
    text = "".join(article.itertext())
    table = {}
    for row in article.findall(".//table-wrap[@id='tbl2']//tbody/tr"):
        fields = ["".join(cell.itertext()) for cell in row]
        table[fields[0]] = fields
    studies, totals = {}, Counter()
    burden, comparison = [], []
    genes = set()
    with closing(load_workbook(io.BytesIO(data["mmc2.xlsx"]), read_only=True, data_only=True)) as wb:
        for accession, label, sheet, trait in STUDIES:
            printed = "GSCST90503278" if label == "Kidney" else accession
            require(printed in text, f"Article accession missing for {label}")
            raw = catalog(data, accession, trait)
            genes.update(raw)
            burden.extend((accession, gene, z, p) for gene, (z, p) in raw.items())
            rows, summary = compare(accession, wb[sheet], raw, table[label])
            summary.update({"trait": trait, "article_accession": printed})
            studies[accession] = summary
            totals.update(summary["counts"])
            comparison.extend(rows)
    report = {
        "pmid": "40073867", "pmcid": "PMC12081281.1", "verified_files": len(PINS),
        "scope": "Public Wald summaries only. No individual-level refit or inference of package calls.",
        "selection": "Union of ST 1–7 and Catalog p < 0.001 by accession and literal gene label.",
        "comparison": "Exact numeric equality after binary64 parsing, including workbook rows above the Catalog cutoff.",
        "table2_strict_cutoffs": CUTOFFS, "distinct_gene_labels": len(genes),
        "totals": dict(totals), "studies": studies,
        "warnings": [
            "Kidney is GSCST90503278 in the article and GCST90503278 in the Catalog metadata.",
            "Table 2 kidney lists EX0C7 while the Catalog lists EXOC7. Neither label was changed.",
            "ST 6 is bladder by worksheet and opening caption. The repeated caption mentions kidney.",
            "Selection and Wald values differ between the workbook and Catalog. Inspect published.tsv before use.",
            "Melanoma DCX has p=0 and an extreme negative Z in the Catalog. Table 2 lists DCX but ST 7 omits it. "
            "Retain the original row and review before inference or logarithmic transformation.",
        ],
    }
    return burden, comparison, report


def write_table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, metavar="NEW")
    args = parser.parse_args()
    try:
        require(not args.out.exists(), "Output already exists. Choose a new --out directory.")
        burden, comparison, report = audit(references(args.refs))
        args.out.mkdir(parents=True)
        write_table(args.out / "burden.tsv", RAW_HEADER, burden)
        write_table(args.out / "published.tsv", COMPARISON_HEADER, comparison)
        with (args.out / "study.json").open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
    except (FileNotFoundError, ImportError) as exc:
        print(f"SKIP3: {exc}. Restore pinned references and use Python with openpyxl. Retry with new --out.",
              file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2: {exc}. No result admitted. Correct the issue and retry with new --out.",
              file=sys.stderr)
        return 2
    for warning in report["warnings"]:
        print("WARNING: " + warning, file=sys.stderr)
    print(json.dumps(report["totals"], sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
