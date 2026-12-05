"""Align each P192 public expression matrix with its submitted gene, cell and CellType labels."""
import argparse
import csv
import gzip
import json
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

from p192_sources import COHORTS, verify


def published_types(path):
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with ZipFile(path) as book:
        strings = ["".join(v.itertext()) for v in ElementTree.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
        labels = {"KOBS": set(), "CRYO/MZ twins": set(), "RYSA": set()}
        for row in sheet.iter(ns + "row"):
            cells = {}
            for cell in row.iter(ns + "c"):
                value = cell.findtext(ns + "v")
                if value is not None:
                    cells[cell.attrib["r"].rstrip("0123456789")] = strings[int(value)] if cell.get("t") == "s" else value
            if cells.get("B") in labels and "G" in cells:
                labels[cells["B"]].add(cells["C"])
    return {k: sorted(v) for k, v in labels.items()}


def read_rows(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def prepare(originals, target):
    cohorts = {}
    verify(originals / "mmc2.xlsx")
    published = published_types(originals / "mmc2.xlsx")
    target.mkdir()
    for cohort, series in COHORTS.items():
        files = {suffix: originals / f"{series}_{suffix}.gz" for suffix in ("features.tsv", "barcodes.tsv", "meta_data.tsv", "matrix.mtx")}
        for path in files.values():
            verify(path)
        features = read_rows(files["features.tsv"])
        if any(len(f) != 1 and (len(f) != 3 or f[0] != f[1] or f[2] != "Gene Expression") for f in features):
            raise ValueError("Unsupported GEO feature format")
        genes = [f[0] for f in features]
        barcodes = [b for b, in read_rows(files["barcodes.tsv"])]
        header, *metadata = read_rows(files["meta_data.tsv"])
        if header == ["SampleID", "CellType"]:
            header = ["", *header]  # The first field name is implicit in these two GEO exports.
        if not header or header[0] != "" or "CellType" not in header or any(len(r) != len(header) for r in metadata):
            raise ValueError("Unexpected annotation table")
        annotations = {row[0]: row[header.index("CellType")] for row in metadata}
        if (len(genes) != len(set(genes)) or len(barcodes) != len(set(barcodes)) or len(annotations) != len(metadata)
                or set(annotations) != set(barcodes) or not all(genes) or not all(barcodes) or not all(annotations.values())):
            raise ValueError("Gene or cell identifiers are duplicated, missing or unmatched")
        with gzip.open(files["matrix.mtx"], "rt", encoding="ascii") as stream:
            if stream.readline().strip() != "%%MatrixMarket matrix coordinate integer general":
                raise ValueError("Expected a public integer coordinate matrix")
            rows, columns, nonzeros = map(int, next(line for line in stream if not line.startswith("%")).split())
        if (rows, columns) != (len(genes), len(barcodes)):
            raise ValueError("GEO expression and annotation dimensions disagree")
        directory = target / cohort
        directory.mkdir()
        with (directory / "genes.tsv").open("x", encoding="utf-8", newline="") as f:
            out = csv.writer(f, delimiter="\t", lineterminator="\n")
            out.writerow(["gene_id"])
            out.writerows((gene,) for gene in genes)
        with (directory / "cells.tsv").open("x", encoding="utf-8", newline="") as f:
            out = csv.writer(f, delimiter="\t", lineterminator="\n")
            out.writerow(["cell_id", "cell_type"])
            out.writerows((cell, annotations[cell]) for cell in barcodes)
        cohorts[cohort] = {
            "geo_series": series, "genes": rows, "nuclei": columns, "matrix_entries": nonzeros,
            "donors_in_public_metadata": len({row[1] for row in metadata}),
            "metadata_in_original_barcode_order": [v[0] for v in metadata] == barcodes,
            "public_CellType": sorted(set(annotations.values())),
            "table_S1_downstream_cell_types": published["CRYO/MZ twins" if cohort == "CRYO" else cohort],
        }
    return cohorts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals", type=Path)
    p.add_argument("new_directory", type=Path)
    p.add_argument("input_summary", type=Path)
    a = p.parse_args()
    a.input_summary.write_text(json.dumps(prepare(a.originals, a.new_directory), indent=2) + "\n", encoding="utf-8")
