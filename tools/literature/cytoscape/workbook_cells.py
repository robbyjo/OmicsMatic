"""Recover the pinned P098 Table 6 cell export directly from the publisher workbook."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from verify_terms import CELLS

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from david_p098_extract import INPUT_SHA256, extract_rows


def recover(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != INPUT_SHA256:
        raise ValueError("Use the original P098 Supplementary Tables workbook MOESM4")
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(["source_row", "source_column", "source_value"])
    with ZipFile(io.BytesIO(data)) as book:
        strings = ["".join(item.itertext()) for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        for number, cells in extract_rows(book, 6, strings):
            for column, value in cells.items():
                writer.writerow([number, column, value])
    payload = stream.getvalue().encode("utf-8")
    if hashlib.sha256(payload).hexdigest() != CELLS:
        raise ValueError("Table 6 cells differ from the verified edition. Check the extraction version")
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if not args.out.parent.is_dir() or args.out.exists():
        parser.error("Choose a new output in an existing directory")
    try:
        payload = recover(args.workbook)
        with args.out.open("xb") as stream:
            stream.write(payload)
    except FileNotFoundError as exc:
        print(f"SKIP3. {exc}. Download the publisher workbook and retry.", file=sys.stderr)
        return 3
    except (OSError, ValueError) as exc:
        print(f"FAIL2. {exc}. Check the workbook and output path.", file=sys.stderr)
        return 2
    print(f"Verified {len(payload)} bytes of P098 Table 6. See {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
