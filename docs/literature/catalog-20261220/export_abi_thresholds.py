#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract per-well Ct thresholds from one Wang Results .xls sheet. No recorded Ct calls are exported."""

import argparse
import math
from pathlib import Path
import re
import sys
import unicodedata


COLUMNS = ((0, "Well"), (1, "Sample Name"), (2, "Target Name"), (19, "Ct Threshold"))
WELL = re.compile(r"[A-H](?:[1-9]|1[0-2])")


def extract(path, xlrd):
    lines = ["sample_id\twell\tdetector\tthreshold\n"]
    seen = set()
    with xlrd.open_workbook(str(path), on_demand=True) as book:
        if "Results" not in book.sheet_names():
            raise ValueError("Expected an XLS workbook with a Results sheet.")
        sheet = book.sheet_by_name("Results")
        if sheet.nrows < 2 or sheet.ncols < 20:
            raise ValueError("Expected a header and at least one well with a Ct Threshold in column 20.")
        for col, label in COLUMNS:
            if sheet.cell_value(0, col) != label:
                raise ValueError(f"Expected {label!r} in Results row 1, column {col + 1}.")
        for row in range(1, sheet.nrows):
            names = []
            for col, label in COLUMNS[:3]:
                cell = sheet.cell(row, col)
                text = cell.value
                if (cell.ctype != xlrd.XL_CELL_TEXT or not text or text != text.strip()
                        or any(unicodedata.category(c) in ("Cc", "Cf", "Zl", "Zp") for c in text)):
                    raise ValueError(f"Results row {row + 1} requires unpadded {label} text without controls.")
                names.append(text)
            well, sample, detector = names
            if not WELL.fullmatch(well) or well in seen:
                raise ValueError(f"Results row {row + 1} requires a unique well from A1 through H12.")
            seen.add(well)
            threshold = sheet.cell(row, 19)
            value = threshold.value
            if threshold.ctype != xlrd.XL_CELL_NUMBER or not math.isfinite(value) or value <= 0:
                raise ValueError(f"Results row {row + 1} requires a positive finite numeric Ct Threshold.")
            lines.append(f"{sample}\t{well}\t{detector}\t{value!r}\n")
    return "".join(lines).encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xls", type=Path, required=True, help="One Wang Results .xls workbook")
    parser.add_argument("--out", type=Path, required=True, help="New UTF-8 TSV file")
    args = parser.parse_args()
    if not args.xls.exists():
        print("SKIPPED. Supply an existing Wang Results workbook with --xls.", file=sys.stderr)
        return 3
    if not args.xls.is_file():
        print("ERROR. --xls must point to a regular workbook file.", file=sys.stderr)
        return 2
    try:
        import xlrd
        if getattr(xlrd, "__version__", None) != "2.0.2":
            raise ImportError("xlrd 2.0.2 required")
    except ImportError:
        print("SKIPPED. Install xlrd with 'python3 -m pip install xlrd==2.0.2' and retry.", file=sys.stderr)
        return 3

    # Read and validate the whole workbook before creating any output. Malformed
    # BIFF records can raise several different low-level exceptions in xlrd.
    try:
        table = extract(args.xls, xlrd)
    except Exception as exc:
        print(f"ERROR. Check the Wang Results workbook. {exc}", file=sys.stderr)
        return 2
    created = False
    try:
        with args.out.open("xb") as output:
            created = True
            output.write(table)
    except FileExistsError:
        print("ERROR. Output already exists. Choose a new --out path.", file=sys.stderr)
        return 2
    except OSError as exc:
        print(f"ERROR. Check the output directory and available space. {exc}", file=sys.stderr)
        if created:
            try:
                args.out.unlink()
            except OSError as cleanup:
                print(f"WARNING. Check the incomplete output file. {cleanup}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
