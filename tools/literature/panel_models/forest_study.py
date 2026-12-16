#!/usr/bin/env python3
"""Prepare the four R033 Extended Data Fig. 6 forest panels from public ST15.

Run with --out NEW [--workbook 41586_2024_7019_MOESM3_ESM.xlsx].
Only the plotted index SNVs are exported. No effect is imputed or pooled.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import urllib.request
from xml.etree import ElementTree as ET
import zipfile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/"
SOURCE = BASE + "41586_2024_7019_MOESM3_ESM.xlsx"
DIGEST = "dffba13427f9cec18291211e1667d13150425839451e1a64abe0a240889a26b9"
SIZE = 985012
COLUMNS = [("AFA", "K", "L"), ("EAS", "P", "Q"), ("EUR", "U", "V"),
           ("HIS", "Z", "AA"), ("SAF", "AE", "AF"), ("SAS", "AJ", "AK")]

# Printed log OR and SE values transcribed from Suzuki et al., Nature (2024),
# Extended Data Fig. 6 (CC BY). ST15 is the source for all emitted values.
# The figure rounds to four decimal places.
FIGURE = {
    "rs1169299": [(0.0218, 0.0096), (-0.0528, 0.0071), (0.0485, 0.0037),
                  (0.0357, 0.0119), (0.0649, 0.0891), (-0.0024, 0.0146)],
    "rs8107974": [(-0.0020, 0.0114), (0.0288, 0.0110), (0.0802, 0.0070),
                  (0.1199, 0.0236), (0.1011, 0.0868), (0.0334, 0.0249)],
    "rs2237884": [(0.0321, 0.0100), (0.0291, 0.0067), (0.0297, 0.0042),
                  (0.0882, 0.0127), (-0.0004, 0.0875), (-0.0326, 0.0165)],
    "rs7766070": [(0.0696, 0.0109), (0.1946, 0.0064), (0.1207, 0.0041),
                  (0.0859, 0.0134), (0.1252, 0.1148), (0.1191, 0.0162)],
}


def st15(raw):
    if len(raw) != SIZE or hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Wrong workbook. Restore the pinned R033 Supplementary Tables file.")
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet15.xml"))
    for row in sheet.findall("./{*}sheetData/{*}row"):
        n = int(row.get("r"))
        if 5 <= n <= 1293:
            values = {}
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    values[cell.get("r").rstrip("0123456789")] = (
                        strings[int(value)] if cell.get("t") == "s" else value)
            yield n, values


def extract(raw, out):
    panels = {}
    seen = set()
    complete = unavailable = 0
    for n, row in st15(raw):
        snv = row["C"]
        if snv in seen:
            raise ValueError(f"Duplicate ST15 index SNV {snv}")
        seen.add(snv)
        pairs = []
        for group, effect, se in COLUMNS:
            pair = (row[effect], row[se])
            if pair == ("N/A", "N/A"):
                unavailable += 1
                continue
            b, s = map(float, pair)
            if not (math.isfinite(b) and math.isfinite(s) and s > 0):
                raise ValueError(f"Invalid ST15 effect or SE for {snv}, {group}")
            pairs.append((group, b, s))
        complete += len(pairs) == len(COLUMNS)
        if snv not in FIGURE:
            continue
        if len(pairs) != len(COLUMNS):
            raise ValueError(f"Missing plotted ancestry for {snv}. Do not impute unavailable pairs.")
        for (group, b, s), (printed_b, printed_s) in zip(pairs, FIGURE[snv]):
            if max(abs(b - printed_b), abs(s - printed_s)) > 0.000050000001:
                raise ValueError(f"ST15 and Fig. 6 differ beyond rounding for {snv}, {group}")
        panels[snv] = (n, row["G"], row["H"], pairs)
    if set(panels) != set(FIGURE) or (len(seen), complete, unavailable) != (1289, 1123, 205):
        raise ValueError("Unexpected ST15 panel membership or missingness")
    receipt = {
        "citation": "Suzuki et al., Nature (2024), doi:10.1038/s41586-024-07019-6, CC BY",
        "source": SOURCE, "sha256": DIGEST, "sheet": "ST15",
        "figure": BASE + "41586_2024_7019_Fig9_ESM.jpg",
        "verification": "All 48 numbers agree with Extended Data Fig. 6 to its displayed precision.",
        "scale": "Log odds ratio for the multi-ancestry risk allele and its standard error",
        "columns": COLUMNS, "index_snvs": len(seen), "all_six_groups": complete,
        "unavailable_pairs": unavailable,
        "scope": "Only the four published examples. No imputation of N/A pairs or cross-group pooling.",
        "panels": {},
    }
    out.mkdir(parents=True, exist_ok=False)
    for snv, (n, risk, other, pairs) in panels.items():
        text = "group\teffect\tse\n" + "".join(f"{g}\t{b}\t{s}\n" for g, b, s in pairs)
        path = out / f"{snv}.tsv"
        path.write_bytes(text.encode("ascii"))
        receipt["panels"][snv] = {"row": n, "risk_allele": risk, "other_allele": other,
                                  "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    (out / "source.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workbook", type=Path, help="optional local copy of the pinned workbook")
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("Use a new --out directory.")
    try:
        if args.workbook:
            raw = args.workbook.read_bytes()
        else:
            with urllib.request.urlopen(SOURCE, timeout=60) as response:
                raw = response.read(SIZE + 1)
    except OSError as exc:
        print(f"SKIP3. Could not read ST15. Supply --workbook with a copy of {SOURCE}. {exc}", file=sys.stderr)
        return 3
    extract(raw, args.out)
    print(f"PASS. Wrote four six-group panels to {args.out}. See source.json for scope and exclusions.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError) as exc:
        print(f"FAIL2. {exc} Correct the problem and retry with a new output directory.", file=sys.stderr)
        sys.exit(2)
