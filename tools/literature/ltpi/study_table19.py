"""Verify four independently legible cells from P147 Supplementary Table 19a against complete GWAS counts."""
import argparse
import hashlib
import json
from pathlib import Path

from pypdf import PdfReader


PDF_NAME = "41588_2025_2370_MOESM1_ESM.pdf"
PDF_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12597826.1/" + PDF_NAME
PDF_SHA = "9db2d62e8173cb551f61973211a5ddf7faf4cad75f240cdf1535669c9d418917"
RGB_SHA = "89059af4137aa0fe2dfbb458c729dbdefa84a0d230e8dd71523116eae1c64966"
# Visual transcription of page 55, cross-checked with Tesseract on individual count cells.
# The six other values in the five-disease scope are intentionally left untranscribed.
TRANSCRIBED = {
    ("Heart_disease", "LTPI"): 5045,
    ("Heart_disease", "PHECODE"): 2208,
    ("Prostate_cancer", "PHECODE"): 2085,
    ("Stroke", "PHECODE"): 2,
}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    pdf = args.stage / PDF_NAME
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Supplementary PDF identity changed")
    page = PdfReader(pdf).pages[54]
    form = page["/Resources"]["/XObject"]["/Meta252"]
    raster = form["/Resources"]["/XObject"]["/Image253"]
    size = [int(raster["/Width"]), int(raster["/Height"])]
    if size != [392, 86] or hashlib.sha256(raster.get_data()).hexdigest() != RGB_SHA:
        raise ValueError("Supplementary Table 19a source raster changed")
    comparison = json.loads((args.stage / "STUDY-COMPARISON.json").read_text())
    verified = []
    unconfirmed = []
    for disease, record in comparison["paired_diseases"].items():
        for method in ("LTPI", "PHECODE"):
            cell = (disease, method)
            if cell not in TRANSCRIBED:
                unconfirmed.append({"disease": disease, "method": method})
                continue
            observed = record["significant_" + method + "_total"]
            if TRANSCRIBED[cell] != observed:
                raise ValueError(f"Source mismatch in {cell}: {observed}")
            verified.append({"disease": disease, "method": method, "printed_count": TRANSCRIBED[cell],
                             "whole_summary_count": observed})
    receipt = {"status": "PASS", "supplement": "Supplementary Table 19a",
               "physical_pdf_page": 55, "xobject_path": ["/Meta252", "/Image253"],
               "source_url": PDF_URL, "pdf_sha256": PDF_SHA, "decoded_rgb_sha256": RGB_SHA,
               "width_height_pixels": size, "verified_cells": verified,
               "visually_unconfirmed_scoped_cells": unconfirmed,
               "threshold": "P < 5e-8, tested on the source LOG10P scale",
               "transcription": "Four cells were read visually from the enlarged source raster and independently checked by cell-level OCR. Only those four were compared to printed numbers."}
    with args.out.open("x", encoding="utf-8") as output:
        json.dump(receipt, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
