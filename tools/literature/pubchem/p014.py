# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract P014 exogenous metabolite annotations from eight unmodified workbooks.

Usage: python p014.py INPUT_DIRECTORY NEW.tsv
Supply P014-4.xlsx through P014-11.xlsx. No network or third-party dependencies.
Keep the authors' source and candidate text for review, including whitespace.
Neither column supplies compound identifiers or confirmed taxonomic assignments.
"""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile


URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851940.1/41586_2025_9843_MOESM{}_ESM.xlsx"
# Table number -> exact worksheet, observed entries, workbook bytes, SHA-256.
BOOKS = {
    4: ("4j. M-D Annotated Exogenous", 15, 2568155,
         "30aefff5151861bc084ea63a5819354af622d1890576fbeac0c8c3398023bcc1"),
    5: ("5j. Annotated Sm Exogenous", 76, 572513,
         "70abc567ac21d214e078db354e975d98b013b7de8e0d54de3a38962268336933"),
    6: ("6j. Gg Annotated Exogenous", 26, 1654372,
         "76f01dc84008c6ce2cf3771bb540a885271c0071dc213a6d21077ad2e9fdbcad"),
    7: ("7j. Gi Annotated Exogenous", 118, 1674278,
         "43347361f9a2deb050b00a0144426573f85e87628e283ef37d9563773e81d100"),
    8: ("8j. Annotated Exogenous", 173, 1588400,
         "03a7ba5c88219306e05cbebc4ce178300cc7442e51ef01b8abb7df8296dc16b1"),
    9: ("9c. Annotated Exogenous", 259, 4191279,
         "44135bc88ce8a1ec853f74099b7cbc9a1176bbcbe8880c19115ffb9bca090553"),
    10: ("10j. Annotated Exogenous", 122, 5933292,
         "c9e8c624c9e4fe6b37651e99c0d42f65bd0a12c6de3e187cbe727f1b708843ed"),
    11: ("11j. Annotated Exogenous", 111, 3181686,
         "ca56ddf6cba5048722c359b0e4a3e1552aa7ddc69f49c6274181972c73f025c5"),
}
FIELDS = ("row_id", "cid", "name", "formula", "mass", "source", "candidate", "list_name")
COLUMNS = {"C": "PubChem ID", "F": "PMID Name", "H": "Formula", "I": "Molecular Weight",
           "O": "PubChem source", "P": "Candidate", "G": "Compound List Name"}


def sheet_rows(data, number, title):
    # All pinned workbooks place the annotated sheet at position j, except 9c.
    index = 3 if number == 9 else 10
    with ZipFile(io.BytesIO(data)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")
        if sheets[index - 1].get("name") != title:
            raise ValueError(f"Unexpected worksheet for table {number}")
        strings = ["".join(node.itertext()) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        worksheet = ET.fromstring(book.read(f"xl/worksheets/sheet{index}.xml"))
    rows = []
    headers = None
    headings = 0
    for row in worksheet.findall("{*}sheetData/{*}row"):
        r = int(row.get("r"))
        if r < 2:
            continue
        values = {}
        for cell in row.findall("{*}c"):
            column = cell.get("r").removesuffix(str(r))
            if column not in COLUMNS:
                continue
            value = cell.findtext("{*}v")
            if value is not None:
                values[column] = strings[int(value)] if cell.get("t") == "s" else value
        if r == 2:
            headers = values
            continue
        if not any(values.values()):
            continue
        # Table 9c interleaves 15 numbered section headings in F with data rows.
        if (number == 9 and not any(v for k, v in values.items() if k != "F")
                and re.fullmatch(r"[0-9]+\. .+", values.get("F", ""))):
            headings += 1
            continue
        key = f"P014_{title.split('.')[0]}_r{r}"
        rows.append([key] + [values.get(c) or "NA" for c in COLUMNS])
    if headers != COLUMNS or headings != (15 if number == 9 else 0):
        raise ValueError(f"Unexpected headers or section headings in {title}")
    return rows


def counts(rows):
    cids = [row[1] for row in rows if re.fullmatch(r"[1-9][0-9]*", row[1])]
    return {"rows": len(rows), "numeric_cids": len(cids), "distinct_cids": len(set(cids)),
            "missing": {key: sum(r[i] == "NA" for r in rows)
                        for i, key in enumerate(FIELDS) if i > 0},
            "both_source_and_candidate": sum(r[5] != "NA" and r[6] != "NA" for r in rows)}


def prepare(directory: Path, target: Path):
    """Verify every workbook before writing an exclusive-create UTF-8 TSV."""
    sources = []
    rows = []
    for n, (title, size, length, digest) in BOOKS.items():
        source = directory / f"P014-{n}.xlsx"
        data = source.read_bytes()
        if len(data) != length or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Unexpected bytes for {source.name}. Restore {URL.format(n + 2)}")
        records = sheet_rows(data, n, title)
        if len(records) != size:
            raise ValueError(f"Unexpected record count in {title}")
        sources.append({"workbook": source.name, "sheet": title, "url": URL.format(n + 2),
                        "bytes": length, "sha256": digest, **counts(records)})
        rows.extend(records)
    if len({row[0] for row in rows}) != len(rows):
        raise ValueError("Duplicate P014 worksheet and row identifiers")
    with target.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)
    return {"sources": sources, "tsv_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
            **counts(rows)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Folder with P014-4.xlsx through P014-11.xlsx")
    parser.add_argument("target", type=Path, help="New TSV file")
    args = parser.parse_args()
    print(json.dumps(prepare(args.directory, args.target), indent=2))
