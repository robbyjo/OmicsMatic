"""Prepare the complete smallest public mouse-brain library for a 5-kb legacy embedding."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import io, sparse


def text(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def prepare(h5ad, metadata, out):
    out.mkdir(parents=True, exist_ok=False)
    with h5py.File(h5ad) as f:
        chrom = list(map(text, f["uns/reference_sequences/reference_seq_name"][:]))
        lengths = np.asarray(f["uns/reference_sequences/reference_seq_length"], dtype=np.int64)
        assert chrom == list(map(text, f["var/index"].attrs["names"]))
        cells = list(map(text, f["obs/index"][:]))
        assert len(set(cells)) == len(cells)
        origin = np.r_[0, np.cumsum(lengths)]
        tile = np.r_[0, np.cumsum((lengths + 499) // 500)]
        bins = np.r_[0, np.cumsum((lengths + 4999) // 5000)]
        assert tile[-1] == int(f["X"].attrs["shape"][1])
        starts = np.asarray(f["obsm/insertion/indptr"])
        tile_starts = np.asarray(f["X/indptr"])
        index, pointers, mismatches = [], [0], 0
        for i in range(len(cells)):
            pos = f["obsm/insertion/indices"][starts[i]:starts[i+1]]
            group = np.searchsorted(origin[1:], pos, side="right")
            pos5 = np.unique(bins[group] + (pos - origin[group]) // 5000)
            tiles = f["X/indices"][tile_starts[i]:tile_starts[i+1]]
            group500 = np.searchsorted(tile[1:], tiles, side="right")
            tile5 = np.unique(bins[group500] + (tiles - tile[group500]) // 10)
            mismatches += len(np.setxor1d(pos5, tile5, assume_unique=True))
            index.append(pos5.astype(np.int32))
            pointers.append(pointers[-1] + len(pos5))
        matrix = sparse.csr_matrix((np.ones(pointers[-1], dtype=np.uint8), np.concatenate(index), pointers),
                                   shape=(len(cells), bins[-1]))
        matrix.sort_indices()
        with (out/"features.tsv").open("w") as stream:
            stream.write("feature\tchromosome\tstart\tend\tstrand\n")
            for name, length in zip(chrom, lengths):
                for start in range(0, int(length), 5000):
                    end = min(start + 5000, int(length))
                    stream.write(f"{name}:{start+1}-{end}\t{name}\t{start+1}\t{end}\t*\n")
        (out/"cells.tsv").write_text("cell\n" + "\n".join(cells) + "\n")
        # scipy's writer handles the transpose directly, preserving feature and barcode order.
        io.mmwrite(str(out/"matrix.mtx"), matrix.T, field="integer", symmetry="general")
        source_entries = len(f["obsm/insertion/indices"])
    # Persist all cell-level annotations only alongside the analysis, never in the public audit.
    sample = "CEMBA190711_8E"
    annotations = {}
    with metadata.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Sample"] == sample:
                annotations[row["Barcode"]] = row
    matched = [annotations.get(cell) for cell in cells]
    if len(annotations) != len(cells) or any(row is None for row in matched):
        raise ValueError("Complete original barcodes must join one-to-one to the published sample annotation.")
    with (out/"labels.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell", "transmitter", "subclass"])
        for cell, row in zip(cells, matched):
            if row:
                writer.writerow([cell, row["NeuronTransmitter"], row["Subclass"]])
    result = {"source": "GSM7876980", "whole_library": True, "cells": len(cells), "chromosomes": len(chrom),
              "source_500bp_bins": int(tile[-1]), "source_insertion_entries": source_entries,
              "bins_5000bp": int(bins[-1]), "occupied_cell_by_5000bp_bins": matrix.nnz,
              "disagreeing_insertion_vs_500bp_binary_cell_bin_entries": mismatches,
              "publisher_metadata_sample_rows": len(annotations), "metadata_cells_matched": sum(v is not None for v in matched),
              "deposited_per_cell_embedding_found_in_h5ad": False}
    (out/"preparation.json").write_text(json.dumps(result, indent=2)+"\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad", type=Path, help="Uncompressed GSM7876980 H5AD")
    parser.add_argument("cellmeta", type=Path, help="Original P043 Supplementary Table 2, text")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.h5ad, args.cellmeta, args.out)))
