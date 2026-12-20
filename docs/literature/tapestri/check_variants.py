# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent Tapestri HDF5 control checks using h5py and NumPy.

Compare the four generated tables against the available calls. Stored flags
and metadata may describe a larger assay than the matrix retained in the file.
See https://missionbio.github.io/mosaic/v2.4.1/4_data_structure.html
"""
import csv
import hashlib
from itertools import chain

import h5py
import numpy as np


def _digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def _compare(path, header, rows):
    """Compare every field, including ID order, missing values and row count."""
    with path.open("r", encoding="utf-8", newline="") as file:
        actual = csv.reader(file, delimiter="\t")
        for i, (seen, expected) in enumerate(zip(actual, chain([header], rows), strict=True), 1):
            if seen != list(expected):
                raise ValueError(f"{path.name} row {i} differs from the control")
    return _digest(path)


def _flags(dataset):
    values = dataset[:]
    if not np.all((values == 0) | (values == 1)):
        raise ValueError(f"Invalid binary mask in {dataset.name}")
    return values.astype(bool)


def _calculate(assay):
    layers = assay["layers"]
    meta = assay["metadata"]
    thresholds = {key: int(meta[key][()]) for key in (
        "mutated_cells_cutoff", "missing_cells_cutoff", "missing_variants_cutoff",
        "af_cutoff", "gq_cutoff", "dp_cutoff")}
    gt = layers["NGT"][:]
    if not np.all((gt >= 0) & (gt <= 3)):
        raise ValueError("Unexpected genotype encoding")
    n_cells, n_variants = gt.shape
    mutated = (gt == 1) | (gt == 2)
    raw = mutated.sum(axis=0)
    candidate = 100 * raw >= n_cells * thresholds["mutated_cells_cutoff"]

    # Only initially recurrent columns have a quality mask in the original export.
    # Process bounded slabs to avoid holding all three quality layers at once.
    mask = np.zeros_like(gt, dtype=bool)
    for start in range(0, n_cells, 128):
        ix = slice(start, start + 128)
        mask[ix] = candidate & (
            (layers["GQ"][ix] < thresholds["gq_cutoff"])
            | (layers["DP"][ix] < thresholds["dp_cutoff"])
            | ((gt[ix] != 0) & (layers["AF"][ix] < thresholds["af_cutoff"])))
    bad = mask.sum(axis=0)
    first = candidate & (100 * bad <= n_cells * thresholds["missing_cells_cutoff"])
    masked_first = mask[:, first].sum(axis=1)
    cells = 100 * masked_first <= first.sum() * thresholds["missing_variants_cutoff"]
    passing = (mutated & ~mask)[cells].sum(axis=0)
    keep = first & (100 * passing >= cells.sum() * thresholds["mutated_cells_cutoff"])
    if not cells.any() or not keep.any():
        raise ValueError("Expected nonempty reference controls")

    raw_cell = mutated.sum(axis=1)
    # The reported passing median still uses the raw calls in the retained rectangle.
    raw_pass = mutated[:, keep].sum(axis=1)
    stored_cells = _flags(assay["ra/filtered"])
    stored_variants = _flags(assay["ca/filtered"])
    diff = (mask != _flags(layers["FILTER_MASK"])).sum(axis=0)
    counts = dict(cells=n_cells, variants=n_variants, genotypes=gt.size,
                  candidates=int(candidate.sum()), masked=int(bad.sum()), first_pass=int(first.sum()),
                  passing_cells=int(cells.sum()), passing_variants=int(keep.sum()),
                  stored_passing_cells=int((~stored_cells).sum()),
                  stored_passing_variants=int((~stored_variants).sum()))
    medians = dict(raw=float(np.median(raw_cell)), passing=float(np.median(raw_pass[cells])),
                   passing_after_mask=float(np.median(_passing_mutations_per_cell(mutated, mask, cells, keep))))
    recomputed = dict(n_passing_cells=counts["passing_cells"], n_passing_variants=counts["passing_variants"],
                      n_variants_per_cell=medians["raw"], n_passing_variants_per_cell=medians["passing"])
    stored = {k: int(meta[k][()]) for k in recomputed}
    disagreements = dict(mask=int(diff.sum()), cells=int((cells != ~stored_cells).sum()),
                         variants=int((keep != ~stored_variants).sum()),
                         metadata={k: dict(stored=stored[k], recomputed=v) for k, v in recomputed.items()
                                   if stored[k] != v})
    report = dict(counts=counts, medians=medians, disagreements=disagreements,
                  metadata=stored, thresholds=thresholds, pipeline_version=meta["pipeline_version"].asstr()[()])

    columns = assay["ca/id"].asstr()[:]
    barcodes = assay["ra/barcode"].asstr()[:]
    if len(set(columns)) != n_variants or len(set(barcodes)) != n_cells:
        raise ValueError("Duplicate or misaligned control identifiers")
    variants = ((columns[i], str(raw[i]), str(bool(candidate[i])).lower(), str(bad[i]),
                 str(bool(first[i])).lower(), str(passing[i]), str(bool(keep[i])).lower(),
                 str(int(stored_variants[i])), str(diff[i])) for i in range(n_variants))
    qc = ((barcodes[i], str(raw_cell[i]), str(masked_first[i]), str(bool(cells[i])).lower(),
           str(int(stored_cells[i])), str(raw_pass[i])) for i in range(n_cells))
    labels = np.array(["0", "1", "2", "NA"])
    header = ["cell", *columns[keep]]

    def matrix(apply_mask):
        for i in np.flatnonzero(cells):
            values = gt[i, keep]
            if apply_mask:
                values = np.where(mask[i, keep], 3, values)
            yield [barcodes[i], *labels[values]]

    tables = {
        "variants.tsv": (["marker", "raw_mutated", "candidate", "masked", "first_pass",
                          "passing_mutated", "retained", "stored_filtered", "mask_differences"], variants),
        "cell_qc.tsv": (["cell", "raw_mutated", "masked_first", "retained", "stored_filtered",
                         "passing_raw_mutated"], qc),
        "cells.tsv": (header, matrix(False)),
        "masked.tsv": (header, matrix(True)),
    }
    return report, tables


def _passing_mutations_per_cell(mutated, mask, cells, keep):
    return (mutated[:, keep] & ~mask[:, keep])[cells].sum(axis=1)


def check(path, root):
    """PASS denotes Java agreement with recomputation. Inspect disagreements with the stored assay."""
    with h5py.File(path, "r") as source:
        report, tables = _calculate(source["assays/dna_variants"])
    report["input_sha256"] = _digest(path)
    report["output_sha256"] = {name: _compare(root / name, *table) for name, table in tables.items()}
    report["status"] = "PASS"
    return report
