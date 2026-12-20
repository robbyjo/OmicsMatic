#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract the seven P187 Table S1 cell counts for private validation only.

Usage: python liver_table.py mmc2.xlsx NEW.tsv
Source: https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx

Use a private output directory. The TSV retains every sample from the table,
including one with missing counts and an observed zero for a different donor.
Only aggregate checks are printed. Keep donor-level outputs out of Git.
"""

import argparse
import csv
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile


SHA256 = "8356c2002059073faca89831181c8dc60d87857ebd408fe1021a7fabc15f73eb"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
# Worksheet column, row 3 header, celltype_dXRNA_res.0.25_harmony, column total.
GROUPS = (
    ("Q", "n_Hepatocytes", "Hepatocytes", 46286),
    ("R", "n_LSEC", "LSEC", 7379),
    ("S", "n_Mesenchymal", "Mesenchymal", 4781),
    ("T", "n_Kupffer", "Kupffer", 4335),
    ("U", "n_NKT", "NK-T", 2701),
    ("V", "n_Cholangiocytes", "Cholangiocytes", 1886),
    ("W", "n_Bcells", "B cells", 1030),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_table(path):
    require(path.stat().st_size == 5884547 and hashlib.sha256(path.read_bytes()).hexdigest() == SHA256,
            "Expected the original P187 Data S1 workbook (mmc2.xlsx, PMC12805840.2)")
    with ZipFile(path) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).find(NS + "sheets")
        require(sheets[0].get("name") == "S1 donorInfo", "Wrong first worksheet")
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
        require(sheet.find(NS + "dimension").get("ref") == "A1:AH43", "Unexpected S1 dimensions")
        columns = {"A": "sample_id", "I": "n_cells", **{col: name for col, name, _, _ in GROUPS}}
        refs = {col + str(i) for col in columns for i in range(3, 44)}
        selected = {c.get("r"): c for c in sheet.iter(NS + "c") if c.get("r") in refs}
        require(selected.keys() == refs, "Missing identifier or count cells")
        strings = {int(c.findtext(NS + "v")) for c in selected.values() if c.get("t") == "s"}
        labels = {}
        with book.open("xl/sharedStrings.xml") as stream:
            index = 0
            for _, item in ET.iterparse(stream):
                if item.tag != NS + "si":
                    continue
                if index in strings:
                    labels[index] = "".join(t.text or "" for t in item.iter(NS + "t"))
                if len(labels) == len(strings):
                    break
                item.clear()
                index += 1

    def value(col, row):
        cell = selected[col + str(row)]
        raw = cell.findtext(NS + "v")
        return labels[int(raw)] if cell.get("t") == "s" else raw

    require(all(value(c, 3) == header for c, header in columns.items()), "Unexpected S1 headers")
    donors = set()
    missing = zeros = 0
    totals = [0] * len(GROUPS)
    rows = []
    for i in range(4, 44):
        donor = value("A", i)
        require(donor and donor.isdigit() and donor not in donors, "Missing or repeated donor identifier")
        donors.add(donor)
        total = value("I", i)
        counts = [value(col, i) for col, _, _, _ in GROUPS]
        if total == "NA":
            require(all(n == "NA" for n in counts), "Inconsistent missing donor counts")
            missing += 1
        else:
            require("NA" not in counts, "Partially missing retained cell counts")
            numbers = [Decimal(n) for n in counts]
            require(all(n >= 0 and n == n.to_integral_value() for n in numbers), "Invalid nucleus count")
            counts = [int(n) for n in numbers]
            require(sum(counts) == Decimal(total) > 0, "Group counts do not sum to the S1 donor total")
            zeros += counts.count(0)
            totals = [a + b for a, b in zip(totals, counts)]
        rows.extend((donor, group[2], n) for group, n in zip(GROUPS, counts))
    require(len(donors) == 40 and missing == 1 and zeros == 1 and totals == [g[3] for g in GROUPS],
            "Unexpected S1 coverage or group totals")
    return rows, dict(donors=len(donors), retained_donors=len(donors) - missing, rows=len(rows),
                      missing_counts=missing * len(GROUPS), zero_counts=zeros, nuclei=sum(totals),
                      nuclei_excluding_B_cells=sum(totals[:-1]), workbook_sha256=SHA256)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    rows, summary = read_table(args.workbook)
    fd = os.open(args.out, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("donor", "cell_type", "cells"))
        writer.writerows(rows)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
