"""Compare the two public P169 variant annotation releases without requiring controlled sequencing data."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from openpyxl import load_workbook


ARTICLE = "https://doi.org/10.1038/s41588-024-01900-w"
CDN = "https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01900-w/MediaObjects/"
SOURCES = {
    "41588_2024_1900_MOESM4_ESM.xlsx": "47517ece44bcb4c055e07716d3db323935a22f75420b495ed44bb7f37c6a2602",
    "41588_2024_1900_MOESM6_ESM.txt": "a4d891a6ad7ab5459e2c51bf35e610da84fe6e53c9cea45e32f7b1276dd5079c",
}
ASSAYS = ("ATAC", "CTCF")


def scores(rows, label):
    variants = {}
    for row in rows:
        key = row["rsid"]
        if not key or key in variants:
            raise ValueError(f"{label} contains an empty or repeated variant identifier: {key!r}")
        result = {}
        for assay in ASSAYS:
            value = str(row[assay])
            if value not in ("0", "2"):
                raise ValueError(f"Unexpected {label} annotation for {key} in {assay}: {value!r}")
            result[assay] = int(value)
        variants[key] = result
    return variants


def read_table(path):
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = workbook["ST2 - Variant annotation"].values
        for header in rows:
            if "rsid" in header and set(ASSAYS).issubset(header):
                return scores((dict(zip(header, row)) for row in rows if any(v is not None for v in row)),
                              "Supplementary Table 2")
        raise ValueError("Variant annotation header missing from Supplementary Table 2")
    finally:
        workbook.close()


def read_figure(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        # The publisher appended nonbreaking spaces to some column labels.
        reader.fieldnames = [name.strip() for name in reader.fieldnames]
        return scores(reader, "Figure 3")


def compare(folder):
    files = {}
    for name, expected in SOURCES.items():
        path = folder / name
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Original publisher checksum differs for {name}")
        files[name] = dict(url=CDN + name, bytes=len(data), sha256=expected)
    table = read_table(folder / "41588_2024_1900_MOESM4_ESM.xlsx")
    figure = read_figure(folder / "41588_2024_1900_MOESM6_ESM.txt")
    missing = sorted(figure.keys() - table.keys())
    mismatches = []
    counts = {}
    for assay in ASSAYS:
        reference = Counter(row[assay] for row in table.values())
        displayed = Counter(row[assay] for row in figure.values())
        for key in figure.keys() & table.keys():
            if figure[key][assay] != table[key][assay]:
                mismatches.append(dict(rsid=key, assay=assay, figure=figure[key][assay], table=table[key][assay]))
        counts[assay] = dict(table2_score_2=reference[2], figure3_score_2=displayed[2])
    return dict(status="DISCREPANCY" if missing or mismatches else "PASS", article=ARTICLE, sources=files,
                table2_unique_variants=len(table), figure3_unique_variants=len(figure), missing_variants=missing,
                compared_scores=len(ASSAYS) * (len(figure) - len(missing)), score_counts=counts,
                score_mismatches=sorted(mismatches, key=lambda r: (r["rsid"], r["assay"])),
                scope="Concordance of published variant-level peak indicators. Both releases came from the authors.",
                reference_workflows_reexecuted=False, genome_wide_peak_coordinates_compared=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.sources)
    with args.out.open("x", encoding="utf-8", newline="\n") as dest:
        json.dump(result, dest, indent=2, allow_nan=False)
        dest.write("\n")
    print(result["status"], result["compared_scores"], "ATAC and CTCF scores compared")
    raise SystemExit(0 if result["status"] == "PASS" else 2)
