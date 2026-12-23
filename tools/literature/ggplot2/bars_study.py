"""Recheck P073 Figure 3a and create separate count and observation inputs."""

import csv
import io
import json
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from zipfile import ZipFile

from openpyxl import load_workbook


DOCS = Path(__file__).resolve().parents[3] / "docs/literature/ggplot2"
MANIFEST_SHA = "8333152d641e777c1e92e3724677f680fb7d6b2ed9f5f4be74e558665cc992d1"
COUNTS_SHA = "572c953fc9ff21dc7f6f97a84d4df6bf1c543775850af779f3028ba52b3ed23b"
REFERENCE_SHA = "232949d1b7342eb6f0ed87110d238e963fc43f731c527e2e888801aa3c794183"
AUTHORS_SCRIPT = ("https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/"
                  "81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure3/Figure3A.R")
SOURCE = "41588_2024_2019_MOESM6_ESM.xlsx"
SUPPLEMENT = "41588_2024_2019_MOESM4_ESM.xlsx"
CELLS = ("Naive CD4+ T", "cm CD4+ T", "CD16+ NK", "CD14+ Monocyte", "Naive CD8+ T",
         "GZMBhi CD8+ T", "CD16+ Monocyte", "GZMKhi CD8+ T", "em CD4+ T", "IGHMlo memory B",
         "Naive B", "cDC2", "MAIT", "Treg", "IGHMhi memory B", "GZMKhi gdT", "cyt CD4+ T",
         "GZMBhi gdT", "CD56+ NK")
CATEGORIES = ("1", "2", "3", "4", ">=5")
KEYS = tuple(product(CELLS, CATEGORIES))
COLUMNS = ["cell", "category", "count", "total", "from_height", "from_point",
           "workbook_count", "supplement_total", "workbook_total"]


def _pinned_text(path, digest):
    data = path.read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"P073 source digest mismatch for {path.name}. Restore the pinned file.")
    return data.decode("utf-8")


def _workbooks(archive, manifest):
    data = archive.read_bytes()
    if len(data) != manifest["bytes"] or sha256(data).hexdigest() != manifest["sha256"]:
        raise ValueError("Restore the public figure archive specified in PUBLIC-FIGURE-REFERENCES.json.")
    sources = manifest["sources"]
    books = {}
    with ZipFile(io.BytesIO(data)) as packaged:
        if sorted(packaged.namelist()) != sorted(sources):
            raise ValueError("Public figure archive member list differs from the pinned manifest.")
        for name, pin in sources.items():
            payload = packaged.read(name)
            if len(payload) != pin["bytes"] or sha256(payload).hexdigest() != pin["sha256"]:
                raise ValueError(f"Public figure archive member failed verification: {name}")
            if name in (SOURCE, SUPPLEMENT):
                books[name] = payload
    return books


def _sheet(data, name, field):
    book = load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    try:
        rows = book[name].iter_rows(min_row=3, max_col=2, values_only=True)
        if next(rows, None) != ("Cell type", field):
            raise ValueError(f"Unexpected P073 column headers in {name}.")
        return list(rows)
    finally:
        book.close()


def _recount(books):
    rows = _sheet(books[SOURCE], "Source Data 1", "Gene ID")
    genes = Counter()
    for i, (cell, label) in enumerate(rows, 4):
        if cell not in CELLS or not isinstance(label, str):
            raise ValueError(f"Invalid cell type or gene label at Source Data 1 row {i}.")
        for gene in label.split(","):
            gene = gene.strip()
            if not gene:
                raise ValueError(f"Empty gene ID at Source Data 1 row {i}.")
            genes[cell, gene] += 1
    if (len(rows), genes.total(), len(genes)) != (11577, 13961, 11480):
        raise ValueError("Unexpected P073 row, expanded gene assignment or cell-gene pair count.")
    bins = Counter((cell, CATEGORIES[min(n, 5) - 1]) for (cell, gene), n in genes.items())
    supplement, trimmed = {}, {}
    for cell, number in _sheet(books[SUPPLEMENT], "Supplementary Table 4", "Number"):
        # readxl defaults to trim_ws=TRUE. Record each affected label before comparing.
        if isinstance(cell, str) and cell != cell.strip():
            trimmed[cell] = cell.strip()
            cell = trimmed[cell]
        if cell not in CELLS or cell in supplement or type(number) is not int or number <= 0:
            raise ValueError(f"Invalid Supplementary Table 4 entry for {cell!r}.")
        supplement[cell] = number
    if set(supplement) != set(CELLS) or {cell for cell, _ in bins} != set(CELLS):
        raise ValueError("Missing P073 cell type in workbook or supplement.")
    return bins, supplement, len(rows), genes.total(), trimmed


def _compare(table, workbook, supplement):
    reader = csv.DictReader(io.StringIO(table), delimiter="\t", quoting=csv.QUOTE_NONE)
    rows = list(reader)
    if reader.fieldnames != COLUMNS or tuple((r["cell"], r["category"]) for r in rows) != KEYS:
        raise ValueError("The P073 comparison must contain all 95 cell and category pairs in order.")
    figure = {(r["cell"], r["category"]): int(r["count"]) for r in rows}
    totals = {}
    for cell in CELLS:
        totals[cell] = (sum(figure[cell, k] for k in CATEGORIES),
                        sum(workbook[cell, k] for k in CATEGORIES), supplement[cell])
    for row in rows:
        cell, category = row["cell"], row["category"]
        count = figure[cell, category]
        expected = tuple(int(row[key]) for key in ("total", "workbook_total", "supplement_total"))
        if (count < 0 or round(float(row["from_height"])) != count
                or round(float(row["from_point"])) != expected[0]
                or workbook[cell, category] != int(row["workbook_count"])
                or totals[cell] != expected):
            raise ValueError(f"P073 count or total mismatch for {cell}, category {category}.")
    same = sum(figure[key] == workbook[key] for key in KEYS)
    if (sum(figure.values()), sum(supplement.values()), same) != (12154, 10717, 50):
        raise ValueError("Unexpected P073 figure, supplement or matching-bin totals.")
    return figure, same


def _write(dest, name, counts):
    bins = ["cell\tcategory\tcount\n"]
    observations = ["cell\tcategory\n"]
    for cell, category in KEYS:
        count = counts[cell, category]
        if count > 0:
            key = f"{cell}\t{category}"
            bins.append(f"{key}\t{count}\n")
            observations.append(f"{key}\n" * count)
    hashes = {}
    for suffix, lines in ((".tsv", bins), ("-rows.tsv", observations)):
        path = dest / (name + suffix)
        data = "".join(lines).encode("utf-8")
        with path.open("xb") as output:
            output.write(data)
        hashes[path.name] = sha256(data).hexdigest()
    return hashes


def prepare(archive: Path, counts: Path, dest: Path) -> dict:
    """Check the released inputs before creating four new UTF-8, LF-delimited TSV files."""
    manifest = json.loads(_pinned_text(DOCS / "PUBLIC-FIGURE-REFERENCES.json", MANIFEST_SHA))
    table = _pinned_text(counts, COUNTS_SHA)
    _pinned_text(Path(__file__).with_name("public_figure_reference.R"), REFERENCE_SHA)
    if AUTHORS_SCRIPT not in (DOCS / "PUBLIC-FIGURES.md").read_text(encoding="utf-8"):
        raise ValueError("P073 authors' Figure3A.R citation differs from the pinned commit.")
    workbook, supplement, rows, assignments, trimmed = _recount(_workbooks(archive, manifest))
    figure, same = _compare(table, workbook, supplement)
    dest.mkdir(parents=True, exist_ok=True)
    sources = {"figure": figure, "workbook": workbook}
    for name in sources:
        for suffix in (".tsv", "-rows.tsv"):
            if (dest / (name + suffix)).exists():
                raise FileExistsError(f"Use a new output directory. Existing file: {name}{suffix}")
    output_hashes = {}
    for name, bins in sources.items():
        output_hashes.update(_write(dest, name, bins))
    return {
        "study": "P073 Figure 3a", "doi": "10.1038/s41588-024-02019-8",
        "cells": list(CELLS), "categories": list(CATEGORIES),
        "rows": rows, "assignments": assignments, "pairs": len(KEYS),
        "figure_total": sum(figure.values()), "workbook_total": workbook.total(),
        "supplement_total": sum(supplement.values()), "same_bins": same,
        "positive_bins": {k: sum(n > 0 for n in v.values()) for k, v in sources.items()},
        "manifest_sha256": MANIFEST_SHA, "archive_sha256": manifest["sha256"],
        "sources_sha256": {k: v["sha256"] for k, v in manifest["sources"].items()},
        "counts_sha256": COUNTS_SHA, "reference_sha256": REFERENCE_SHA,
        "supplement_trim_ws": trimmed,
        "output_sha256": output_hashes, "authors_script": AUTHORS_SCRIPT,
        "authors_script_in_archive": False,
        "scope": [
            "Figure counts use the pinned PDF readback. The PDF digest is checked without remeasuring it.",
            "Workbook and supplement totals differ from the plot and are retained separately.",
            "Repeated rows exercise the count statistic. They do not recover individual gene identities.",
            "The authors' 15,106 internal records are unavailable. Only the script citation and the "
            "local reference R script are checked. Tracked text hashes use LF line endings.",
        ],
    }
