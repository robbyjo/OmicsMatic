#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check P040 Supplementary Table 5 against the 40 markers in the saved study SNR results."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import sys


HERE = Path(__file__).resolve().parent
SNR = "docs/literature/p040-spatial/P040-FIGS1-MARKER-SNR.tsv"
SNR_SHA256 = "00ba8ce3cb879bfc94da2ecb3dbbfe9adc06b9ecc79ca696f6f42f0ac957d777"
PDF = "P040-cohort.pdf"
PDF_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/41586_2026_10954_MOESM1_ESM.pdf"
PDF_SHA256 = "6b453149e90fd7fc428d07629c56e74a5197b0fab15fc9b614b894b9e7e3ca8e"
HEADER = "metal\tpanel_label\tdownstream_label\n"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table5(raw, pdfplumber):
    with pdfplumber.open(io.BytesIO(raw)) as pdf:
        lines = pdf.pages[5].extract_text().splitlines()
    require(lines[0].startswith("Supplementary Table 5") and
            lines[2].split() == ["ANTIBODY", "DILUTION", "LABEL", "COMPANY", "CLONE", "#CAT"],
            "Expected the IMC antibody panel on PDF page 6. Check pdfplumber 0.11.9.")
    rows = []
    for line in lines[3:]:
        match = re.fullmatch(r"(.+?) +[0-9]+ +([0-9]{3})([A-Z][a-z]?) +.+", line)
        require(match, f"Unrecognized Table 5 row {line!r}. Check the PDF text extraction.")
        label, mass, element = match.groups()
        rows.append((int(mass), element + mass, label))
    require(len(rows) == len({r[0] for r in rows}) == 40, "Expected 40 distinct isotope masses.")
    return sorted(rows)


def verify(refs, pdfplumber):
    raw = (refs / PDF).read_bytes()
    require(len(raw) == 692468 and hashlib.sha256(raw).hexdigest() == PDF_SHA256,
            f"Restore the original {PDF} from {PDF_URL}. Size or SHA-256 mismatch.")
    panel = table5(raw, pdfplumber)
    snr = (HERE.parents[2] / SNR).read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(snr).hexdigest() == SNR_SHA256, f"Restore the pinned {SNR}.")
    results = list(csv.DictReader(io.StringIO(snr.decode("utf-8")), delimiter="\t"))
    require(len(results) == len({r["marker"] for r in results}) == 40 and
            all(r["cells"] == "870277" for r in results), "Unexpected SNR marker or cell counts.")

    # Compare the two independent sources by position. The SNR table itself has no metal tags.
    expected = [f"{tag}\t{label}\t{r['marker']}\n" for (_, tag, label), r in zip(panel, results)]
    actual = (HERE / "panel.tsv").read_text(encoding="utf-8").splitlines(keepends=True)
    require(len(actual) == 41 and actual[0] == HEADER, "Restore the header and 40 rows of panel.tsv.")
    for i, row in enumerate(expected, 1):
        require(actual[i] == row, f"Check panel.tsv row {i + 1}. Expected {row.rstrip()!r}.")
    differences = [
        {"metal": tag, "panel_label": label, "downstream_label": r["marker"]}
        for (_, tag, label), r in zip(panel, results) if label != r["marker"]
    ]
    return {
        "paper": "P040", "doi": "10.1038/s41586-026-10954-1", "status": "PASS",
        "scope": "Supplementary Table 5 ordered by isotope mass versus study SNR row order",
        "pdf": {"source": PDF_URL, "page": 6, "sha256": PDF_SHA256, "pdfplumber": pdfplumber.__version__},
        "downstream": {"source": SNR, "sha256_lf": SNR_SHA256, "cells": 870277},
        "panel_sha256_lf": hashlib.sha256("".join(actual).encode("utf-8")).hexdigest(),
        "counts": {"channels": len(panel), "exact_label_matches": len(panel) - len(differences),
                   "different_labels": len(differences)},
        "differences": differences,
        "warnings": [
            "Both label columns are preserved. Their positional correspondence does not establish "
            "the contents of the unpublished panel2.csv or the original acquisition order.",
            "No P040 MCD or ROI text file was tested. CyTOF acquisition and ilastik channel selection "
            "remain unverified."
        ]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path, help=f"Directory containing {PDF}")
    parser.add_argument("--out", type=Path, help="Optional new JSON report file")
    args = parser.parse_args()
    try:
        import pdfplumber
    except ImportError as exc:
        parser.exit(3, f"SKIP3. Install pdfplumber==0.11.9 in the verification environment. {exc}\n")
    try:
        report = verify(args.refs, pdfplumber)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Restore {PDF} under --refs and both project TSVs. Missing {exc.filename}\n")
    except (OSError, ValueError, IndexError, KeyError, csv.Error) as exc:
        parser.exit(2, f"FAIL2. P040 panel verification failed. {exc}\n")
    payload = json.dumps(report, indent=2, allow_nan=False)
    if args.out is not None:
        try:
            with args.out.open("x", encoding="utf-8", newline="\n") as out:
                out.write(payload + "\n")
        except OSError as exc:
            parser.exit(2, f"FAIL2. Supply a new writable JSON file for --out. {exc}\n")
    for warning in report["warnings"]:
        print("WARNING.", warning, file=sys.stderr)
    print(payload)


if __name__ == "__main__":
    main()
