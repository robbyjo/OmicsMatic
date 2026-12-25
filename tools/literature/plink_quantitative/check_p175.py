#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit P175 aggregate PheWAS tables S1, S2 and S4 without participant data.

Supply the two files from BASE as local paths. The optional TSV preserves
the exact Table S4 P and FDR cell values and workbook order.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13504339.1/"
FILES = {
    "mmc2.xlsx": "84fe299792aa0ff58dc436d76da70f5e0a9ffb85365a26292c624ddd605d23aa",
    "PMC13504339.1.xml": "775c8c04cb014e3c8f88d773fe7edd96586a19e16ff44a10488a704b47951528",
}
# Crosswalk by Table S1 item number. Only these traits occur in Table S4.
ITEMS = {
    "RBC": 1, "PLATELET": 3, "HB": 4, "HCT": 5, "MCV": 6, "MCHC": 8,
    "HBA1C": 9, "FASTING_GLUCOSE": 10, "T_CHO": 13, "TG": 14,
    "HDL_C": 15, "HEARTBEAT": 17, "T_BILIRUBIN": 18, "ALBUMIN": 19,
    "GAMMA_GT": 22, "AFP": 23, "URIC_ACID": 26, "MICROALB": 29,
    "BONE_EXAM_RESULT": 30,
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def pinned(path, name):
    data = path.read_bytes()
    check(hashlib.sha256(data).hexdigest() == FILES[name], "Restore " + BASE + name)
    return data


def sheets(data):
    with ZipFile(io.BytesIO(data)) as book:
        # The pinned workbook uses sequential relationship IDs even though
        # sheetId values aren't sequential (S4 has sheetId=3).
        workbook = ET.fromstring(book.read("xl/workbook.xml"))
        strings = ["".join(t.text or "" for t in item.findall(".//{*}t"))
                   for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        for i in (1, 2, 4):
            node = workbook.findall(".//{*}sheet")[i-1]
            check(node.get("name") == f"Table S{i}", "Unexpected worksheet order")
            sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{i}.xml"))
            rows = []
            for row in sheet.findall(".//{*}row"):
                cells = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value is not None:
                        column = cell.get("r").rstrip("0123456789")
                        cells[column] = strings[int(value)] if cell.get("t") == "s" else value
                if cells:
                    rows.append(cells)
            yield rows


def check_article(data):
    root = ET.fromstring(data)
    paragraphs = ["".join(p.itertext()) for p in root.findall(".//body//p")]
    methods = next((p for p in paragraphs if "PLINK v.1.9" in p and "PheWAS" in p), "")
    for anchor in ("74,854", "30 physiological", "rank-based inverse-normal", "PC1–10",
                   "genotyping batch", "age", "sex", "BMI", "hepatitis B and C",
                   "applied globally", "FDR ≤ 0.05"):
        check(anchor in methods, "Check article methods for " + anchor)
    results = next((p for p in paragraphs if "Table S4" in p and "PheWAS" in p), "")
    for anchor in ("160 of 168", "150 variants", "MCV", "MCHC", "rs768318915"):
        check(anchor in results, "Check article results for " + anchor)
    check(any("rs2072114" in p and "15 traits" in p for p in paragraphs), "Check Figure 4C")


def verify(book, xml):
    check_article(xml)
    panel, variants, hits = sheets(book)
    traits = {int(r["C"]): r["D"].strip() for r in panel[2:] if "C" in r}
    classes = {int(r["C"]): r["B"] for r in panel[2:] if "C" in r and "B" in r}
    check(list(traits) == list(range(1, 31)) and len(set(traits.values())) == 30, "S1 panel")
    check(len(classes) == 6 and classes[18] == "Liver function" and classes[24] == "Renal function", "S1 classes")
    check(variants[1]["C"] == "ID" and variants[1]["K"] == "rsID", "S2 headers")
    # Match by original ID. Some probe IDs differ from their rsID.
    keys = [r["C"] for r in variants[2:] if "C" in r]
    check(len(set(keys)) == len(keys) == 168, "S2 variant count")
    check([hits[1][k] for k in "BEFGH"] == ["ID", "PHENOTYPE", "BETA", "P", "FDR"], "S4 headers")

    effects = {}
    export = []
    current = None
    for row in hits[2:]:
        if "E" not in row:
            check(not {"F", "G", "H"}.intersection(row), "Unlabeled S4 result")
            continue
        current = row.get("B", current)  # S4 prints ID only at the start of a block.
        trait = row["E"]
        check(current in keys and trait in ITEMS, f"Unknown S4 pair {current}, {trait}")
        values = effects.setdefault(current, {})
        check(trait not in values, f"Duplicate S4 pair {current}, {trait}")
        values[trait] = float(row["F"])
        check(math.isfinite(values[trait]) and 0 < float(row["G"]) <= float(row["H"]) <= .05,
              f"Invalid association for {current}, {trait}")
        export.append((trait, current, row["G"], row["H"]))

    check(len(export) == 419 and len(effects) == 160, "S4 association count")
    check({r[0] for r in export} == ITEMS.keys(), "S4 trait set")
    paired = {k: d for k, d in effects.items() if "MCV" in d and "MCHC" in d}
    standard = sum(d["MCV"] > 0 > d["MCHC"] for d in paired.values())
    reverse = [k for k, d in paired.items() if d["MCV"] < 0 < d["MCHC"]]
    check((len(paired), standard, reverse) == (150, 149, ["rs768318915"]), "Figure 4A directions")
    check(len(effects["rs2072114"]) == 15, "Figure 4C count")

    # If S4 contains the complete significant prefix, the omitted upper tail
    # cannot lower a BH value at or below the significance cutoff.
    total = len(keys) * len(traits)
    ordered = sorted((float(p), float(q)) for _, _, p, q in export)
    bound = 1.
    errors = []
    for rank in range(len(ordered), 0, -1):
        p, published = ordered[rank-1]
        bound = min(bound, p * total / rank)
        check(math.isclose(bound, published, rel_tol=1e-10, abs_tol=0.), f"Global BH rank {rank}")
        errors.append(abs(bound - published))
    return {
        "study": "P175", "doi": "10.1016/j.ajhg.2026.07.002",
        "sources": {BASE + name: digest for name, digest in FILES.items()},
        "reported_sample_size": 74854, "trait_classes": len(classes), "traits": len(traits),
        "liver_items": [traits[k] for k in range(18, 24)],
        "variants": len(keys), "tests": total, "reported_associations": len(export),
        "significant_variants": len(effects), "significant_traits": len(ITEMS),
        "mcv_mchc_both": len(paired), "mcv_positive_mchc_negative": standard,
        "opposite_directions": reverse, "rs2072114_traits": len(effects["rs2072114"]),
        "global_bh": {"matches": len(errors), "max_absolute_error": max(errors),
                      "largest_published_fdr": max(q for _, q in ordered)},
        "limitations": [
            "Global BH agrees if S4 contains the complete significant prefix. The article specifies global FDR.",
            f"The other {total-len(export)} P values are unavailable. No missing tests were imputed.",
            "No individual records, per-test sample sizes or standard errors. Regression fits and the exact rank transformation are unverified.",
        ],
    }, export


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, help="local mmc2.xlsx")
    parser.add_argument("article", type=Path, help="local PMC13504339.1.xml")
    parser.add_argument("--export", type=Path, help="write the reported rows to a new TSV")
    args = parser.parse_args()
    try:
        result, rows = verify(pinned(args.workbook, "mmc2.xlsx"), pinned(args.article, "PMC13504339.1.xml"))
        if args.export:
            with args.export.open("x", newline="", encoding="utf-8") as f:
                writer = csv.writer(f, delimiter="\t", lineterminator="\n")
                writer.writerow(["trait", "id", "p", "fdr"])
                writer.writerows(rows)
        print(json.dumps(result, indent=2))
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Supply the local files and an existing output directory. {exc}\n")
    except (OSError, ValueError, KeyError, IndexError) as exc:
        parser.exit(2, f"FAIL2. Check the P175 input revision and use a fresh output path. {exc}\n")


if __name__ == "__main__":
    main()
