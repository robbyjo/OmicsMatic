# SPDX-License-Identifier: GPL-3.0-or-later
"""Check two public Parse PBMC controls, starting after the vendor's cell calling.

The matrix defines the expected Java counts. Record differences with the vendor
metadata and HTML without changing any source counts to force a match.
"""

import csv
import gzip
import html
import io
import re
from collections import defaultdict
from pathlib import Path

import numpy as np


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _dimensions(stream):
    require(stream.readline().strip().lower() == b"%%matrixmarket matrix coordinate integer general",
            f"Expected Matrix Market integer coordinates in {stream.name}")
    line = stream.readline()
    while line.startswith(b"%"):
        line = stream.readline()
    rows, columns, stored = map(int, line.split())
    return rows, columns, stored


def _chunks(stream, stored):
    """Read complete lines in bounded blocks, including explicitly stored zeros."""
    total = 0
    while block := stream.read(8 * 1024 * 1024):
        if not block.endswith(b"\n"):
            block += stream.readline()
        entries = np.loadtxt(io.BytesIO(block), comments=None, dtype=np.int64, ndmin=2)
        require(entries.shape[1] == 3, f"Malformed triple after entry {total} in {stream.name}")
        total += len(entries)
        yield entries
    require(total == stored, f"{stream.name} declares {stored} entries but contains {total}")


def _matrices(source, result, metadata, genes, barcode):
    cells, features = len(metadata), len(genes)
    molecules, detected = np.zeros((2, cells), dtype=np.int64)
    totals, expressing = np.zeros((2, features), dtype=np.int64)
    zeros = []
    with (gzip.open(source) if source.suffix == ".gz" else source.open("rb")) as original, \
            (result / "matrix.mtx").open("rb") as exported:
        rows, cols, stored = _dimensions(original)
        genes_out, cells_out, n_out = _dimensions(exported)
        require((rows, cols, stored) == (cells, features, stored) == (cells_out, genes_out, n_out),
                "Matrix dimensions or stored entry count differ")
        output = _chunks(exported, stored)
        remaining = np.empty((0, 3), dtype=np.int64)
        last = last_count = matched = 0
        for triples in _chunks(original, stored):
            cell, gene, values = triples.T
            require(1 <= cell.min() and cell.max() <= cells and 1 <= gene.min() and gene.max() <= features
                    and values.min() >= 0, f"Invalid coordinates or counts in {source}")
            # Legacy repeats its terminal zero coordinate. Preserve both stored
            # records but reject any repeated coordinate involving a positive.
            order = (cell - 1) * features + gene
            delta = np.diff(order)
            require(order[0] >= last and (delta >= 0).all(), f"Unordered entry in {source}")
            repeat = np.flatnonzero(delta == 0)
            require((order[0] != last or (last_count == 0 and values[0] == 0))
                    and not values[repeat].any() and not values[repeat + 1].any(),
                    f"Repeated coordinate with positive count in {source}")
            last, last_count = order[-1], values[-1]
            for i, j, _ in triples[values == 0]:
                zeros.append({"barcode": metadata[i - 1][barcode], "gene_id": genes[j - 1][0],
                              "gene_name": genes[j - 1][1], "cell": int(i), "gene": int(j)})
            # Weighted bincount is exact for these controls (nonnegative totals below 2**53).
            positive = values > 0
            molecules += np.bincount(cell - 1, weights=values, minlength=cells).astype(np.int64)
            detected += np.bincount(cell[positive] - 1, minlength=cells)
            totals += np.bincount(gene - 1, weights=values, minlength=features).astype(np.int64)
            expressing += np.bincount(gene[positive] - 1, minlength=features)
            while len(triples):
                if not len(remaining):
                    remaining = next(output, None)
                    require(remaining is not None, f"Truncated {exported.name} after {matched} entries")
                n = min(len(remaining), len(triples))
                require(np.array_equal(remaining[:n, 0], triples[:n, 1])
                        and np.array_equal(remaining[:n, 1], triples[:n, 0])
                        and np.array_equal(remaining[:n, 2], triples[:n, 2]),
                        f"Transposed coordinates or counts differ in entries {matched + 1}..{matched + n}")
                remaining, triples = remaining[n:], triples[n:]
                matched += n
        require(not len(remaining) and next(output, None) is None, f"Surplus entries in {exported.name}")
    return molecules, detected, totals, expressing, zeros


def _check(path, expected, header=None):
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        if header:
            require(next(rows, None) == header.split(), f"Unexpected {path.name} header")
        for index, values in enumerate(expected, 1):
            require(next(rows, None) == list(map(str, values)), f"{path.name} data row {index} differs")
        require(next(rows, None) is None, f"Surplus rows in {path.name}")


def _summary(molecules, detected):
    return {"cells": len(molecules), "molecules": int(molecules.sum()),
            "median_molecules": float(np.median(molecules)), "median_genes": float(np.median(detected)),
            "at_least_1000": int((molecules >= 1000).sum())}


def _samples(path, metadata, molecules, detected):
    groups = defaultdict(list)
    for i, row in enumerate(metadata):
        groups[row["sample"]].append(i)
    expected = {s: _summary(molecules[ix], detected[ix]) for s, ix in groups.items()}
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        require(rows.fieldnames == "sample cells molecules median_molecules median_genes at_least_1000".split(),
                "Unexpected samples.tsv header")
        seen = set()
        for row in rows:
            sample = row["sample"]
            require(sample in expected and sample not in seen and None not in row, "Invalid sample row")
            seen.add(sample)
            for key, value in expected[sample].items():
                number = float if key.startswith("median_") else int
                require(number(row[key]) == value, f"{key} differs for {sample}")
        require(seen == set(groups), "Missing samples in samples.tsv")
    return expected


def _report(path):
    table = path.read_text(encoding="utf-8")
    fields = {"Estimated Number of Cells": "cells", "Median Transcripts/Cell": "median_molecules",
              "Median Genes/Cell": "median_genes"}
    metrics = {}
    for tr in re.finditer(r"<tr\b[^>]*>(.*?)</tr>", table, re.I | re.S):
        text = " ".join(html.unescape(re.sub(r"<[^>]+>", " ", tr[1])).split()).removeprefix("hg38 ")
        label, _, value = text.rpartition(" ")
        if label in fields:
            metrics[fields[label]] = int(value.replace(",", ""))
        if len(metrics) == len(fields):
            return metrics
    raise ValueError(f"Missing published metrics in {path.name}")


def _verify(inputs, result, prefix, gene_file, matrix_file, report, barcode):
    with (inputs / (prefix + gene_file)).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        require(next(reader) == ["gene_id", "gene_name", "genome"], "Unexpected gene header")
        genes = list(reader)
    with (inputs / (prefix + "cell_metadata.csv")).open(encoding="utf-8-sig", newline="") as f:
        metadata = list(csv.DictReader(f))
    _check(result / "genes.tsv", genes)
    _check(result / "barcodes.tsv", ([r[barcode]] for r in metadata))
    molecules, detected, totals, expressing, zeros = _matrices(
        inputs / (prefix + matrix_file), result, metadata, genes, barcode)
    _check(result / "features.tsv",
           ((*g, total, count) for g, total, count in zip(genes, totals, expressing, strict=True)),
           "gene_id gene_name genome molecules detected_cells")
    _check(result / "cells.tsv",
           ((r[barcode], r["sample"], r["species"], n, d, "true" if n >= 1000 else "false")
            for r, n, d in zip(metadata, molecules, detected, strict=True)),
           "barcode sample species molecules detected at_least_1000")
    samples = _samples(result / "samples.tsv", metadata, molecules, detected)
    summary = _summary(molecules, detected)
    vendor = _report(inputs / (prefix + report))
    differences = [{"barcode": r[barcode], "tscp_count": int(r["tscp_count"]), "gene_count": int(r["gene_count"]),
                    "matrix_molecules": int(n), "matrix_detected": int(d)}
                   for r, n, d in zip(metadata, molecules, detected, strict=True)
                   if n != int(r["tscp_count"]) or d != int(r["gene_count"])]
    report_diff = {key: {"published": value, "matrix": summary[key]}
                   for key, value in vendor.items() if value != summary[key]}
    return {**summary, "genes": len(genes), "distinct_gene_ids": len({g[0] for g in genes}),
            "distinct_gene_names": len({g[1] for g in genes}), "nnz": int(detected.sum()),
            "stored_entries": int(detected.sum()) + len(zeros), "explicit_zeros": zeros,
            "duplicate_zeros": len(zeros) - len({(z["cell"], z["gene"]) for z in zeros}), "samples": samples,
            "vendor_summary": vendor, "discrepancies": {"metadata": differences, "report": report_diff}}


def verify(inputs: Path, legacy: Path, mini: Path) -> dict:
    """Compare both complete Java exports, retaining disagreements between vendor sources."""
    return {
        "legacy": _verify(inputs, legacy, "", "genes.csv", "DGE.mtx.gz", "summary.html", "bc_index"),
        "mini": _verify(inputs, mini, "mini-", "all_genes.csv", "count_matrix.mtx",
                        "all-sample_analysis_summary.html", "bc_wells"),
    }
