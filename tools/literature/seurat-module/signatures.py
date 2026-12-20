#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract four published P167 cell-state signatures from the versioned workbook.

Paper: https://doi.org/10.1038/s41588-025-02353-5
Source: https://pmc-oa-opendata.s3.amazonaws.com/PMC12597830.1/41588_2025_2353_MOESM4_ESM.xlsx

The Methods cite Tables 6 and 9 for cell-state signatures. In the deposited
workbook those sheets contain cluster DEGs and cell proportions. Tables 8 and
11 explicitly label the signatures. Table 4 is the assay panel and cannot
supply the separate lineage signatures. Keep the original labels, gene symbols
and within-column order. Ignore empty cells, reject within-set duplicates and
retain cross-set overlap (HMGB2 and GNLY). No synonyms or expression filters.
"""

import argparse
import hashlib
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SHA256 = "249638a448535fa37dafe88a9a97fc5b8f0b14731465b8dff430d5496ae82529"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
TABLES = (
    ("Supplementary Table 8", "Cell cycle signatures", (("G1/S signature", 4), ("G2/M signature", 10))),
    ("Supplementary Table 11", "T cell functional state signatures",
     (("Cytotoxic signature", 10), ("Exhaustion signature", 14))),
)


def extract(source):
    payload = source.read_bytes()
    if hashlib.sha256(payload).hexdigest() != SHA256:
        raise ValueError("Supply the unchanged P167 supplementary workbook from the cited PMC release")
    rows = []
    with ZipFile(BytesIO(payload)) as book:
        strings = ["".join(t.text or "" for t in item.iter(NS + "t"))
                   for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        paths = {r.attrib["Id"]: r.attrib["Target"]
                 for r in ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))}
        sheets = {s.attrib["name"]: paths[s.attrib[REL]]
                  for s in ET.fromstring(book.read("xl/workbook.xml")).iter(NS + "sheet")}
        for name, title, columns in TABLES:
            sheet = ET.fromstring(book.read("xl/" + sheets[name]))
            cells = {c.attrib["r"]: strings[int(c.findtext(NS + "v"))]
                     for c in sheet.iter(NS + "c") if c.find(NS + "v") is not None}
            if cells.pop("A1") != name + ". " + title:
                raise ValueError(f"Unexpected title in {name}")
            for letter, (module, count) in zip("AB", columns):
                if cells.pop(letter + "2") != module:
                    raise ValueError(f"Unexpected signature heading in {name}")
                genes = [cells.pop(f"{letter}{i}") for i in range(3, count + 3)]
                if len(set(genes)) != count or any(not g or not g.isalnum() for g in genes):
                    raise ValueError(f"Unexpected or repeated gene in {module}")
                rows.extend((module, gene) for gene in genes)
            if cells:
                raise ValueError(f"Unexpected additional data in {name}")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    signatures = extract(args.workbook)
    with args.output.open("x", encoding="utf-8", newline="") as out:
        out.write("module\tgene\n")
        for label, symbol in signatures:
            out.write(f"{label}\t{symbol}\n")
