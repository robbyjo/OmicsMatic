# SPDX-License-Identifier: GPL-3.0-or-later
"""Turn the unmodified AJHG P193 Table S2 into ld-screen inputs without splitting intron groups."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

SHEET = "P193-mmc3.xlsx"
SHA = "8108dba57834842de1432ae65927be3377d303daa290e020d575cb85245d6185"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc3.xlsx"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(book):
    if digest(book) != SHA:
        raise ValueError("Expected the unmodified Table S2 from " + URL)
    with zipfile.ZipFile(book) as z:
        strings = ["".join(item.itertext()) for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    for row in sheet.findall(".//{*}row"):
        number = int(row.get("r"))
        if number < 8:
            continue
        fields = {}
        for cell in row.findall("{*}c"):
            name = re.match(r"[A-Z]+", cell.get("r")).group()
            value = cell.findtext("{*}v", "")
            fields[name] = strings[int(value)] if cell.get("t") == "s" else value
        if any(fields.values()):
            record = tuple(fields[key] for key in "ABCDEFG")
            if any(not s or any(c in s for c in "\r\t\n") for s in record):
                raise ValueError(f"Unexpected record at row {number}")
            yield str(number), *record


def write(path, header, data):
    with path.open("x", encoding="utf8", newline="\n") as f:
        f.write(header + "\n")
        for record in data:
            f.write("\t".join(record) + "\n")


def prepare(book, directory):
    records = list(rows(book))
    queries, targets, pairs = set(), set(), []
    for line, _, event, ids, gwas, _, trait, _ in records:
        # Only the query rsID list expands against the single GWAS marker.
        # The gene and intron labels remain exactly as printed in this row.
        targets.add((gwas, trait))
        for query in ids.split(","):
            if not all(re.fullmatch(r"rs[0-9]+", k) for k in (query, gwas)):
                raise ValueError(f"Unexpected marker at row {line}")
            queries.add((query, event))
            pairs.append((query, gwas, line))
    unique = {(a, b) for a, b, _ in pairs}
    report = dict(source=URL, sha256=SHA, rows=len(records),
                  grouped_events=len({e for _, e in queries}), traits=len({t for _, t in targets}),
                  query_ids=len({a for a, _ in queries}), target_ids=len({b for b, _ in targets}),
                  pair_occurrences=len(pairs), distinct_ordered_pairs=len(unique),
                  direct_occurrences=sum(a == b for a, b, _ in pairs), direct_markers=sum(a == b for a, b in unique))
    if (len(records), len(unique), len(pairs), report["direct_markers"]) != (7202, 10688, 18506, 673):
        raise ValueError("Check the original workbook structure")
    directory.mkdir()
    write(directory / "source.tsv", "ROW\tGENE\tEVENT\tQUERY_IDS\tID2\tGWAS_GENE\tTRAIT\tPMID", records)
    write(directory / "queries.tsv", "ID\tEVENT", sorted(queries))
    write(directory / "targets.tsv", "ID\tTRAIT", sorted(targets))
    write(directory / "reported.tsv", "ID1\tID2\tROW", pairs)
    report["tables"] = {f.name: digest(f) for f in sorted(directory.glob("*.tsv"))}
    (directory / "source.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.table, args.directory), indent=2))
