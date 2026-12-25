# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract two paired columns from each of the first two blocks of P051 ED 6J.

These are public quantitative observations for a density software check.
The workbook does not supply the original hub-level UMAP coordinates here.
"""
import argparse
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import sys
from urllib.error import URLError
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZipFile


URL = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/"
       "41586_2025_9807_MOESM18_ESM.xlsx?md5=59e28fd877394d2e4dae3a3792dbd7b7")
SHA256 = "ec63724747be78f3b81ef45c26cb7bb3c398aa573fdf402ea2314f5518a7a4df"
SIZE = 5762655
SHEET = "ED 6J"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

# Stable TSV group names, literal source labels, label/X/Y columns, last Excel row.
# G1 labels the second block and H1 is CD11b. Its CD14/PD-L1 pair is in I/J.
BLOCKS = (
    ("naive", "naïve", "A", "B", "C", 4028),
    ("flu_intravascular", "flu intravascular", "G", "I", "J", 37463),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def checked(data):
    require(len(data) == SIZE and sha256(data).hexdigest() == SHA256,
            "Unexpected P051 workbook. Restore the original MOESM18 XLSX and check SHA-256.")
    return data


def fetch(book: Path):
    """Only create a missing workbook after checking the entire download."""
    with urlopen(URL, timeout=90) as response:
        data = checked(response.read(SIZE + 1))
    with book.open("xb") as stream:
        stream.write(data)


def worksheet(archive):
    sheets = ET.fromstring(archive.read("xl/workbook.xml"))
    matches = [s.get(REL) for s in sheets.iter(NS + "sheet") if s.get("name") == SHEET]
    require(len(matches) == 1 and matches[0], "Expected one ED 6J sheet")
    rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    targets = [rel.get("Target") for rel in rels if rel.get("Id") == matches[0]]
    require(targets == ["worksheets/sheet6.xml"], "Unexpected ED 6J worksheet target")
    return "xl/" + targets[0]


def verify_headers(cells, strings):
    expected = {"H1": "CD11b"}
    for _, label, group, x, y, _ in BLOCKS:
        expected.update({group + "1": label, x + "1": "CD14", y + "1": "PD-L1"})
    for address, name in expected.items():
        cell = cells.get(address)
        require(cell is not None and cell.get("t") == "s", f"Missing header {address}")
        index = cell.findtext(NS + "v", "")
        require(index.isdigit() and int(index) < len(strings) and strings[int(index)] == name,
                f"Expected {name} at {address}")


def number(cell, address):
    require(cell is not None and cell.get("t", "n") == "n" and cell.find(NS + "f") is None,
            f"Missing, nonnumeric or calculated value at {address}")
    value = cell.findtext(NS + "v", "")
    require(value and not any(c.isspace() for c in value) and math.isfinite(float(value)),
            f"Invalid value at {address}")
    return value  # Preserve the original numeric spelling, including trailing precision.


def extract(archive):
    strings = ["".join(node.text or "" for node in si.iter(NS + "t"))
               for si in ET.fromstring(archive.read("xl/sharedStrings.xml")).iter(NS + "si")]
    groups = {key: [] for key, *_ in BLOCKS}
    previous = 0
    with archive.open(worksheet(archive)) as source:
        for _, row in ET.iterparse(source):
            if row.tag != NS + "row":
                continue
            n = int(row.attrib["r"])
            require(n == previous + 1, f"Missing or repeated Excel row before {n}")
            previous = n
            records = row.findall(NS + "c")
            cells = {c.attrib["r"]: c for c in records}
            require(len(cells) == len(records), f"Repeated cell at Excel row {n}")
            if n == 1:
                verify_headers(cells, strings)
            else:
                for key, _, _, x, y, last in BLOCKS:
                    a, b = f"{x}{n}", f"{y}{n}"
                    if n > last:
                        require(a not in cells and b not in cells, f"Unexpected values at {a} or {b}")
                        continue
                    first, second = number(cells.get(a), a), number(cells.get(b), b)
                    groups[key].append(f"ED6J_{x}{y}_{n}\t{key}\t{first}\t{second}\n")
            row.clear()
    for key, _, _, _, _, last in BLOCKS:
        require(len(groups[key]) == last - 1, f"Incomplete ED 6J block {key}")
    return groups


def prepare(book: Path, dest: Path):
    """Verify the exact published workbook and create a new TSV without imputation."""
    with book.open("rb") as stream:
        data = checked(stream.read(SIZE + 1))
    with ZipFile(io.BytesIO(data)) as archive:
        groups = extract(archive)
    payload = ("id\thub\tX\tY\n" + "".join(line for lines in groups.values() for line in lines)).encode("utf8")
    with dest.open("xb") as stream:
        stream.write(payload)
    return {
        "paper": "P051", "doi": "10.1038/s41586-025-09807-0",
        "url": URL, "sha256": SHA256, "bytes": SIZE, "sheet": SHEET,
        "X": "CD14", "Y": "PD-L1", "id_format": "ED6J_<column pair>_<Excel row>",
        "rows": sum(map(len, groups.values())), "tsv_sha256": sha256(payload).hexdigest(),
        "groups": {key: {"source_label": label, "label_cell": group + "1", "columns": [x, y],
                         "first_row": 2, "last_row": last, "rows": len(groups[key])}
                   for key, label, group, x, y, last in BLOCKS},
        "scope": "Software control using the first two ED 6J measurement blocks only. "
                 "The hub column identifies source blocks. These are not UMAP coordinates or published hub calls.",
        "column_check": "G1 is a group label. H1 is CD11b. The second CD14 and PD-L1 pair occupies I and J.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("book", type=Path, help="Path to the unmodified P051 MOESM18 workbook")
    parser.add_argument("dest", type=Path, help="New output TSV path")
    parser.add_argument("--fetch", action="store_true", help="Download and check the workbook if absent")
    args = parser.parse_args()
    try:
        if args.dest.exists():
            raise FileExistsError(f"Choose a new destination. File exists at {args.dest}")
        if not args.book.exists():
            if not args.fetch:
                parser.exit(3, "SKIP3. Supply the P051 MOESM18 workbook or use --fetch if permitted.\n")
            fetch(args.book)
        report = prepare(args.book, args.dest)
    except (URLError, TimeoutError) as exc:
        parser.exit(3, f"SKIP3. Download unavailable. Supply the original workbook locally. {exc}\n")
    except (ValueError, KeyError, OSError, BadZipFile, ET.ParseError) as exc:
        parser.exit(2, f"FAIL2. Check the source, checksum and output path. {exc}\n")
    print("WARNING. " + report["scope"], file=sys.stderr)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
