"""Prepare one human P108 tissue/trait at a time from the two unmodified supplemental workbooks."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
import zipfile

ADULT = "af3676b700cd3f11f1584010ef0424a0fd32ad8230b8e9511e6e568970a3a544"
DEV = "1cc697337fbb830585ba3092129046b5fd9923373ae3ae8c3fec1e8f0b286605"
DEV_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10703692.1/41588_2023_1560_MOESM17_ESM.xlsx"
COLUMNS = ["Dataset","Trait","Method","Gene","HGNC","Transcript","Chromosome","Start","End","Biotype","Z","P",
           "Permutation P","R2","Top GWAS SNP","Top GWAS P"]
TRAITS = {"ADHD","ALZ","ASD","BP","BV","CortTH","ICV","MDD","NTSM","PANIC","SCZ","PTSD","OCD","AN","CDG"}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
NOMINAL = ["Gene","Transcript","Z","P","Permutation P","R2","Top GWAS SNP","Top GWAS P"]


def sheet_rows(path, expected):
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest() != expected:
            raise ValueError("Public workbook differs: " + path.name)
    with zipfile.ZipFile(path) as z:
        strings = ["".join(node.itertext()) for node in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open("xl/worksheets/sheet1.xml") as source:
            for _, node in ET.iterparse(source, events=["end"]):
                if node.tag != NS + "row":
                    continue
                values = [""] * len(COLUMNS)
                for cell in node:
                    letters = re.match(r"([A-Z]+)", cell.attrib["r"])[1]
                    col = ord(letters) - ord("A")
                    value = cell.findtext(NS + "v") or ""
                    values[col] = strings[int(value)] if cell.get("t") == "s" else value
                node.clear()
                yield values


def prepare(path, tissue, digest, out):
    rows = sheet_rows(path, digest)
    if next(rows) != COLUMNS:
        raise ValueError("Workbook headers changed")
    counts = Counter()
    by_trait = defaultdict(dict)
    for values in rows:
        counts["worksheet_rows"] += 1
        row = dict(zip(COLUMNS, values))
        if any(row[k] in ("", "NA", "#N/A", "NaN") for k in NOMINAL):
            counts["incomplete_nominal_row"] += 1
            continue
        trait, gene, transcript = row["Trait"], row["Gene"], row["Transcript"]
        z = float(row["Z"])
        if trait not in TRAITS:
            raise ValueError("Unexpected trait " + trait)
        by_feature = by_trait[trait]
        saved = by_feature.get(transcript)
        if saved is not None:
            counts["duplicate_transcript"] += 1
            if abs(saved[0]) >= abs(z):
                continue
        # The manuscript first orders by descending abs(Z), retains the first
        # transcript occurrence, then excludes nonfinite Z and the MHC interval.
        mhc = row["Chromosome"] == "6" and float(row["Start"]) < 35e6 and float(row["End"]) > 27e6
        by_feature[transcript] = (z, counts["worksheet_rows"], gene, row["P"], row["Permutation P"], mhc)
    if by_trait.keys() != TRAITS:
        raise ValueError("Missing trait in " + tissue)
    for trait, features in sorted(by_trait.items()):
        records = sorted(features.items(), key=lambda pair: (-abs(pair[1][0]), pair[1][1]))
        with (out / (tissue + "-" + trait + ".tsv")).open("x", newline="") as dest:
            writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
            writer.writerow(["Gene","Transcript","P","permute.P"])
            for transcript, (z, _, gene, p, perm, mhc) in records:
                if not math.isfinite(z):
                    counts["nonfinite_Z"] += 1
                elif mhc:
                    counts["MHC"] += 1
                else:
                    writer.writerow([gene, transcript, p, perm])
                    counts["eligible_transcript_rows"] += 1
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adult", type=Path, required=True)
    parser.add_argument("--developmental", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--developmental-reference-receipt", type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    info = {t: prepare(path,t,digest,args.out) for path,t,digest in
            [(args.adult,"Adult",ADULT),(args.developmental,"Developmental",DEV)]}
    (args.out / "intake.json").write_text(json.dumps(info,indent=2) + "\n")
    if args.developmental_reference_receipt:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        obj = mirror_original(args.developmental, "P108-SupplementaryData13.xlsx",
            dict(source=DEV_URL,bytes=116050652,sha256=DEV), "gs://fhs-data/joehanes/omicsmatic/references/isotwas/P108-v1/")
        args.developmental_reference_receipt.write_text(json.dumps(dict(objects=[obj]),indent=2) + "\n")
