# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify R033 Supplementary Tables 6, 7 and 9 and extract the published coefficients.

The n column is the number of assigned index variants in the complete cluster.
It does not establish the number used in any individual phenotype fit.
"""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import re
import sys
from urllib.error import URLError
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZipFile


URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx"
SHA256 = "dffba13427f9cec18291211e1667d13150425839451e1a64abe0a240889a26b9"
SIZE = 985012
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
BLOCKS = (("D", "E", "F"), ("G", "H", "I"), ("J", "K", "L"), ("M", "N", "O"),
          ("P", "Q", "R"), ("S", "T", "U"), ("V", "W", "X"), ("Y", "Z", "AA"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def checked(data):
    require(len(data) == SIZE and sha256(data).hexdigest() == SHA256,
            "Unexpected R033 workbook. Restore the original MOESM3 XLSX and verify its SHA-256.")
    return data


def fetch(book: Path):
    """Create a missing workbook only after checking the complete download."""
    with urlopen(URL, timeout=90) as response:
        data = checked(response.read(SIZE + 1))
    with book.open("xb") as stream:
        stream.write(data)


def tables(archive):
    book = ET.fromstring(archive.read("xl/workbook.xml"))
    rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    strings = ["".join(t.text or "" for t in si.iter(NS + "t"))
               for si in ET.fromstring(archive.read("xl/sharedStrings.xml")).iter(NS + "si")]
    for index in (6, 7, 9):
        name = f"ST{index}"
        ids = [s.get(REL) for s in book.iter(NS + "sheet") if s.get("name") == name]
        require(len(ids) == 1 and ids[0], f"Expected one {name} worksheet")
        paths = [r.get("Target") for r in rels if r.get("Id") == ids[0]]
        require(paths == [f"worksheets/sheet{index}.xml"], f"Unexpected {name} worksheet target")
        root = ET.fromstring(archive.read("xl/" + paths[0]))
        result = {}
        for row in root.iter(NS + "row"):
            n = int(row.attrib["r"])
            require(n not in result, f"Duplicate {name} row {n}")
            cells = result[n] = {}
            for cell in row.findall(NS + "c"):
                address = cell.attrib["r"]
                match = re.fullmatch(r"([A-Z]+)([1-9][0-9]*)", address)
                require(match and int(match[2]) == n and match[1] not in cells,
                        f"Duplicate or misplaced {name}!{address}")
                require(cell.find(NS + "f") is None, f"Unexpected formula in {name}!{address}")
                value = cell.findtext(NS + "v")
                if value is None:
                    continue
                kind = cell.get("t", "n")
                if kind == "s":
                    require(value.isdigit() and int(value) < len(strings), f"Invalid label at {name}!{address}")
                    value = strings[int(value)]
                else:
                    require(kind == "n", f"Unexpected type at {name}!{address}")
                cells[match[1]] = (kind, value)
        yield result


def value(sheet, row, col, name, kind="s"):
    cell = sheet.get(row, {}).get(col)
    address = f"{name}!{col}{row}"
    require(cell is not None and cell[0] == kind, f"Missing or mistyped {address}")
    raw = cell[1]
    require(raw and raw == raw.strip() and raw.isprintable(), f"Invalid value at {address}")
    if kind == "n":
        require(math.isfinite(float(raw)), f"Nonfinite number at {address}")
    return raw


def counts(st6, st9):
    require(st6[3]["C"] == ("s", "Index SNV") and st6[3]["E"] == ("s", "Cluster assignment"),
            "Unexpected ST6 identifiers")
    require(st9[3]["A"] == ("s", "Cluster") and st9[3]["B"] == ("s", "Number of SNVs"),
            "Unexpected ST9 headings")
    expected = {}
    for n in range(4, 12):
        label = value(st9, n, "A", "ST9")
        raw = value(st9, n, "B", "ST9", "n")
        require(label not in expected and raw.isdigit() and int(raw) > 0, f"Invalid ST9 cluster at row {n}")
        expected[label] = int(raw)
    ids = set()
    assignments = Counter()
    for n in range(5, 1294):
        variant = value(st6, n, "C", "ST6")
        require(re.fullmatch(r"rs[0-9]+", variant) and variant not in ids, f"Invalid or duplicate ST6!C{n}")
        ids.add(variant)
        assignments[value(st6, n, "E", "ST6")] += 1
    require(assignments == expected, "ST6 assignments disagree with ST9 cluster counts")
    return expected


def extract(st7, group_counts):
    require(st7[3]["B"] == ("s", "Trait acronym") and st7[3]["C"] == ("s", "Trait"),
            "Unexpected ST7 trait headings")
    for label, cols in zip(group_counts, BLOCKS):
        require(value(st7, 3, cols[0], "ST7") == label, f"ST7 and ST9 differ at {cols[0]}3")
        # The original workbook's Beta subheadings have a trailing blank.
        require([st7[4][col] for col in cols] == [("s", "Beta "), ("s", "SE"), ("s", "P-value")],
                f"Wrong ST7 coefficient headings at {cols[0]}4")
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(("stratum", "group", "n", "estimate", "se", "published_p"))
    traits = set()
    inconsistent = 0
    for n in range(5, 42):
        trait = value(st7, n, "B", "ST7")
        require(trait not in traits, f"Repeated trait acronym at ST7!B{n}")
        traits.add(trait)
        variances = []
        for (group, size), cols in zip(group_counts.items(), BLOCKS):
            beta, se, p = [value(st7, n, col, "ST7", "n") for col in cols]
            require(float(se) > 0 and 0 <= float(p) <= 1, f"Invalid SE or P at ST7!{cols[0]}{n}")
            # This is a diagnostic for one model assumption only. Preserve every printed triple.
            variances.append(size * float(se)**2)
            writer.writerow((trait, group, size, beta, se, p))
        if max(variances) > (1 + 1e-8) * min(variances):
            inconsistent += 1
    return buf.getvalue().encode("utf8"), inconsistent


def prepare(book: Path, dest: Path):
    """Verify the pinned bytes and all source cells before creating a new TSV."""
    with book.open("rb") as stream:
        data = checked(stream.read(SIZE + 1))
    with ZipFile(io.BytesIO(data)) as archive:
        st6, st7, st9 = tables(archive)
    group_counts = counts(st6, st9)
    payload, inconsistent = extract(st7, group_counts)
    require(payload.count(b"\n") == 297, "Expected exactly 296 published triples")
    with dest.open("xb") as stream:
        stream.write(payload)
    return {
        "paper": "R033", "url": URL, "sha256": SHA256, "bytes": SIZE,
        "sheet": "ST7", "strata": 37, "rows": 296, "group_counts": group_counts,
        "total": sum(group_counts.values()), "tsv_sha256": sha256(payload).hexdigest(),
        "count_source": "ST9 A4:B11 checked against unique ST6 C5:C1293 assignments in E5:E1293",
        "variance_check": {"relative_tolerance": 1e-8, "inconsistent_strata": inconsistent},
        "warnings": [
            "n counts all assigned index variants per cluster. Trait-specific sample sizes are unverified.",
            f"In {inconsistent}/37 traits, n times SE squared varies across clusters beyond relative tolerance "
            "1e-8. Check trait coverage and variance assumptions before using a pooled model. "
            "No published values were replaced.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("book", type=Path, help="Original R033 MOESM3 workbook")
    parser.add_argument("dest", type=Path, help="New output TSV path")
    parser.add_argument("--fetch", action="store_true", help="Download and verify the workbook if absent")
    args = parser.parse_args()
    try:
        if args.dest.exists() or args.book.resolve() == args.dest.resolve():
            raise FileExistsError(f"Choose a new, distinct destination for the TSV. Check {args.dest}")
        if not args.book.exists():
            if not args.fetch:
                parser.exit(3, "SKIP3. Supply the R033 MOESM3 workbook or use --fetch if permitted.\n")
            fetch(args.book)
        report = prepare(args.book, args.dest)
    except (URLError, TimeoutError) as exc:
        parser.exit(3, f"SKIP3. Download unavailable. Supply the original workbook locally. {exc}\n")
    except (ValueError, KeyError, OSError, BadZipFile, ET.ParseError) as exc:
        parser.exit(2, f"FAIL2. Check the source, checksum and output path. {exc}\n")
    for message in report["warnings"]:
        print("WARNING. " + message, file=sys.stderr)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
