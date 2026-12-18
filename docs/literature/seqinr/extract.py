#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract P223 Tables S11 and S21 from the pinned AJHG supplement.

Only the published junction counts and their transcript-level checks are used.
The junction numbers are table ordinals, with no implied genomic coordinates.
"""
import argparse
import errno
import hashlib
import io
import os
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZipFile


SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11339655.1/mmc2.xlsx"
LENGTH = 6410861
SHA256 = "5c2e1da55f2c1ea052983061f8935cfae893732fedc6f5986cdc5ba1f47146da"
# The sheet paths and tab-specific header spellings are fixed by the source digest.
# Cohort, worksheet number, junction prefix, width, transcript rows, junction cells.
TABLES = (("S11", 12, "JC", 70, 21, 490), ("S21", 22, "JC_", 25, 30, 200))
FIELDS = {2: "Gene", 3: "Transcript", 5: "Median", 6: ">7 Reads across 75% of Junctions"}


def column(address, row):
    match = re.fullmatch(r"([A-Z]+)([1-9][0-9]*)", address)
    if match is None or int(match[2]) != row:
        raise ValueError(f"Invalid cell address in row {row}")
    number = 0
    for char in match[1]:
        number = number * 26 + ord(char) - ord("A") + 1
    return number


def read_sheet(archive, number, shared):
    root = ET.fromstring(archive.read(f"xl/worksheets/sheet{number}.xml"))
    rows = {}
    for item in root.findall("./{*}sheetData/{*}row"):
        i = int(item.attrib["r"])
        if i < 4:
            continue
        values = {}
        for cell in item.findall("{*}c"):
            j = column(cell.attrib["r"], i)
            # Skip the empty margin, TPM column and trailing blank cells.
            raw = cell.findtext("{*}v")
            if j in (1, 4) or not raw:
                continue
            if j in values:
                raise ValueError(f"Repeated cell at row {i}, column {j}")
            kind = cell.get("t", "n")
            if kind == "s" and raw.isdigit():
                shared.add(int(raw))
                values[j] = int(raw)
            elif kind == "n":
                values[j] = raw
            else:
                raise ValueError(f"Unexpected cell type at row {i}, column {j}")
        if values:
            if i in rows:
                raise ValueError(f"Repeated row {i}")
            rows[i] = values
    return rows


def labels(archive, wanted):
    # Resolve only shared strings referenced by these two tables.
    result = {}
    with archive.open("xl/sharedStrings.xml") as source:
        index = 0
        for _, item in ET.iterparse(source, events=("end",)):
            if item.tag.endswith("}si"):
                if index in wanted:
                    result[index] = "".join(t.text or "" for t in item.findall(".//{*}t"))
                item.clear()
                index += 1
                if len(result) == len(wanted):
                    break
    if result.keys() != wanted:
        raise ValueError("Unresolved workbook labels")
    return result


def extract(path):
    with path.open("rb") as source:
        data = source.read(LENGTH + 1)
    if len(data) != LENGTH or hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError(f"Wrong workbook. Restore the original unedited supplement from {SOURCE}")
    with ZipFile(io.BytesIO(data)) as archive:
        wanted = set()
        tables = {key: read_sheet(archive, sheet, wanted) for key, sheet, *_ in TABLES}
        names = labels(archive, wanted)

    measurements = ["cohort\tgene\ttranscript\tjunction\treads"]
    expected = ["cohort\tgene\ttranscript\tn\tmedian\tsupported"]
    transcripts = {}
    for cohort, _, prefix, width, nrows, total in TABLES:
        rows = tables[cohort]
        if list(rows) != list(range(4, 5 + nrows)):
            raise ValueError(f"Unexpected {cohort} row order or count")
        for row in rows.values():
            for key, value in row.items():
                if isinstance(value, int):
                    row[key] = names[value]
        header = dict(FIELDS)
        header.update({6 + j: prefix + str(j) for j in range(1, width + 1)})
        if rows[4] != header:
            raise ValueError(f"Unexpected {cohort} headers")
        count = 0
        seen = set()
        for i in range(5, 5 + nrows):
            row = rows[i]
            gene, transcript, median, support = (row[k] for k in FIELDS)
            if not gene.strip() or any(c in gene for c in "\t\r\n"):
                raise ValueError(f"Invalid {cohort} gene at row {i}")
            if not re.fullmatch(r"ENST[0-9]{11}\.[0-9]+", transcript) or transcript in seen:
                raise ValueError(f"Invalid or repeated {cohort} transcript at row {i}")
            if not re.fullmatch(r"[0-9]+(?:\.5)?", median) or support not in ("Yes", "No"):
                raise ValueError(f"Invalid published summary in {cohort} row {i}")
            seen.add(transcript)
            transcripts[transcript] = None
            n = max(row) - 6
            if not 1 <= n <= width or set(row).difference(FIELDS) != set(range(7, 7 + n)):
                raise ValueError(f"Missing or nonconsecutive junctions in {cohort} row {i}")
            key = f"{cohort}\t{gene}\t{transcript}"
            for j in range(1, n + 1):
                reads = row[6 + j]
                if not re.fullmatch(r"[0-9]+", reads):
                    raise ValueError(f"Invalid read count at {cohort} row {i}, junction {j}")
                measurements.append(f"{key}\t{j}\t{reads}")
            # The expectations must be independent of any new summary calculation.
            expected.append(f"{key}\t{n}\t{median}\t{support}")
            count += n
        if count != total:
            raise ValueError(f"Unexpected junction count in {cohort}")
    return {"measurements.tsv": measurements, "expected.tsv": expected,
            "ids.tsv": ["transcript", *transcripts]}


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.exit(2, f"FAIL2. {message}. Run with --help to check the arguments.\n")


def main():
    parser = Parser(description=__doc__)
    parser.add_argument("--workbook", required=True, type=Path, help=SOURCE)
    parser.add_argument("--out", required=True, type=Path, help="New output directory")
    args = parser.parse_args()
    os.umask(0o077)
    try:
        import zlib  # Required for compressed XLSX members.
        if os.path.lexists(args.out):
            raise FileExistsError(f"Existing output preserved. Choose a new directory instead of {args.out}")
        if not args.workbook.is_file():
            raise FileNotFoundError(f"Supply the original workbook from {SOURCE}")
        if not args.out.parent.is_dir():
            raise FileNotFoundError(f"Create a writable parent for {args.out}")
        files = extract(args.workbook)
        args.out.mkdir(mode=0o700)
        for name, lines in files.items():
            with (args.out / name).open("xb") as stream:
                stream.write(("\n".join(lines) + "\n").encode("utf-8"))
        for name, lines in files.items():
            print(f"{name}  {len(lines) - 1} records")
        return 0
    except (FileNotFoundError, PermissionError, ImportError) as error:
        print(f"SKIP3. {error}. Restore Python with zlib, the workbook and write access or skip.", file=sys.stderr)
        return 3
    except (BadZipFile, KeyError, ET.ParseError, ValueError, OSError) as error:
        if isinstance(error, OSError) and error.errno == errno.EROFS:
            print(f"SKIP3. {error}. Use a writable location or skip.", file=sys.stderr)
            return 3
        print(f"FAIL2. {error}. Check the workbook and output path. Retry in a new directory.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
