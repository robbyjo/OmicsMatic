#!/usr/bin/env python3
"""Check all emitted CellBin cell/gene summaries against the independent gene-major index."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(2**20), b""):
            h.update(b)
    return h.hexdigest()


def text(value):
    return bytes(value).split(b"\0", 1)[0].decode("utf-8")


def check(path, output):
    with h5py.File(str(path), "r") as f:
        g = f["cellBin"]
        cells = g["cell"][:]
        genes = g["gene"][:]
        exp = g["geneExp"]
        assert len(exp) == len(g["cellExp"])
        lengths = genes["cellCount"].astype("int64")
        offsets = np.append(0, np.cumsum(lengths))
        # Older GEF uses offset zero for empty genes anywhere on the gene axis.
        stored = genes["offset"].astype("int64")
        assert offsets[-1] == len(exp) and np.all(stored[lengths > 0] == offsets[:-1][lengths > 0])
        ncell = len(cells)
        cell_total = np.zeros(ncell, dtype="int64")
        cell_degree = np.zeros(ncell, dtype="int64")
        gene_total = np.zeros(len(genes), dtype="int64")
        gene_degree = np.zeros(len(genes), dtype="int64")
        # Published CellBin stores an independently indexed gene-major copy.
        # Read consecutive genes together to avoid re-reading compressed chunks.
        for i in range(0, len(genes), 128):
            stop = min(i + 128, len(genes))
            first = offsets[i]
            block = exp[first:offsets[stop]]
            for j in range(i, stop):
                records = block[offsets[j]-first:offsets[j+1]-first]
                ids = records["cellID"].astype("int64")
                counts = records["count"].astype("int64")
                assert np.all((ids >= 0) & (ids < ncell)) and np.all(counts >= 0)
                pos = counts > 0
                np.add.at(cell_total, ids[pos], counts[pos])
                distinct = np.unique(ids[pos])
                cell_degree[distinct] += 1
                gene_total[j] = counts.sum()
                gene_degree[j] = len(distinct)

    with (output / "cells.tsv").open(encoding="utf8", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        for j, ref in enumerate(cells):
            row = next(rows)
            expected = [j, ref["id"], cell_degree[j], cell_total[j], ref["geneCount"], ref["expCount"],
                        ref["dnbCount"], ref["area"]]
            actual = [int(row[k]) for k in ("cell_index", "cell_id", "detected_genes", "umi_count",
                                            "stored_gene_count", "stored_umi_count", "dnb_count", "area")]
            assert actual == expected and float(row["x"]) == ref["x"] and float(row["y"]) == ref["y"], (j, row)
        assert next(rows, None) is None
    with (output / "genes.tsv").open(encoding="utf8", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        for j, ref in enumerate(genes):
            row = next(rows)
            gid = text(ref["geneID" if "geneID" in ref.dtype.names else "geneName"])
            assert row["gene_id"] == gid and row["gene_name"] == text(ref["geneName"])
            expected = [j, gene_degree[j], gene_total[j], ref["cellCount"], ref["expCount"]]
            actual = [int(row[k]) for k in ("gene_index", "detected_cells", "umi_count", "stored_cell_count",
                                            "stored_umi_count")]
            assert actual == expected, (j, row)
        assert next(rows, None) is None
    assert gene_total.sum() == cell_total.sum()
    return {"source_file": path.name, "source_sha256": digest(path), "cells_compared": len(cells),
            "genes_compared": len(genes), "positive_cell_gene_pairs": int(cell_degree.sum()),
            "umi_count": int(cell_total.sum()), "coordinate_mismatches": 0, "count_mismatches": 0,
            "independent_matrix": "/cellBin/geneExp", "native_matrix": "/cellBin/cellExp",
            "cells_tsv_sha256": digest(output / "cells.tsv"), "genes_tsv_sha256": digest(output / "genes.tsv")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.source, args.output), indent=2))
