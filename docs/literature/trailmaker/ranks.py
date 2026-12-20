# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently verify Parse sample summaries, per-round wells and every barcode rank.

The inputs are the deposited cell metadata, not the Java matrix outputs. GSE299740
already contains the study selection. For GSE335423 only the public ten-transcript
floor applies. The 5,415-transcript tie check illustrates why a single global cutoff
cannot reproduce the separate 110,728-nucleus Seurat object.
"""

from collections import defaultdict
import csv
from decimal import Decimal
import gzip
import hashlib
from operator import itemgetter
from pathlib import Path
from statistics import median


PINS = {
    "GSE299740_cell_metadata.csv.gz": "d5748ee177ee5d592e7950212d40b7e563d85dd2c1a9e4d5ba2374fbd4cd7f8c",
    "GSE335423_cell_metadata.csv.gz": "9ca04766ab350c705cd71dd2c0e9bf21c4cb4dcce4fc92226e6dfaf6cceecb5a",
}
SAMPLES = ["sample", "cells", "transcripts", "reads", "median_genes", "median_transcripts", "median_reads"]
WELLS = ["round", "well", "cells", "transcripts", "reads"]
RANKS = ["sample", "rank", "bc_wells", "genes", "transcripts", "reads", "pass"]


def _expected(path, minimum):
    groups = defaultdict(list)
    wells = [{}, {}, {}]
    above = tied = floor = 0
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        header = next(rows)
        if header != ["bc_wells", "sample", "species", "gene_count", "tscp_count", "mread_count",
                      "bc1_wind", "bc2_wind", "bc3_wind", "bc1_well", "bc2_well", "bc3_well"]:
            raise ValueError("Unexpected deposited cell metadata schema")
        for barcode, sample, _, genes, transcripts, reads, _, _, _, w1, w2, w3 in rows:
            t, r = int(transcripts), int(reads)
            groups[sample].append((barcode, int(genes), t, r))
            if t < minimum:
                continue
            above += t > 5415
            tied += t == 5415
            floor += t == 10
            for plate, well in zip(wells, (w1, w2, w3)):
                bucket = plate.get(well)
                if bucket is None:
                    plate[well] = [1, t, r]
                else:
                    bucket[0] += 1
                    bucket[1] += t
                    bucket[2] += r

    sample_values = {}
    for sample, records in groups.items():
        # Python's stable sort preserves the original metadata ordinal within each tie.
        records.sort(key=itemgetter(2), reverse=True)
        passed = [item for item in records if item[2] >= minimum]
        if passed:
            sample_values[sample] = (len(passed), sum(map(itemgetter(2), passed)),
                                     sum(map(itemgetter(3), passed)),
                                     *(median(map(itemgetter(i), passed)) for i in (1, 2, 3)))
    well_values = {(str(i), name): tuple(totals) for i, plate in enumerate(wells, start=1)
                   for name, totals in plate.items()}
    return groups, sample_values, well_values, above, tied, floor


def _table(path, expected_header, expected, key_count):
    pending = expected.copy()
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, None) != expected_header:
            raise ValueError(f"Unexpected columns in {path.name}")
        for line, row in enumerate(reader, start=2):
            key = row[0] if key_count == 1 and row else tuple(row[:key_count])
            if key not in pending or tuple(map(Decimal, row[key_count:])) != pending.pop(key):
                raise ValueError(f"Unexpected, duplicate or inconsistent {path.name} row {line}")
    if pending:
        raise ValueError(f"Missing {len(pending)} rows in {path.name}")


def _ranks(path, groups, minimum):
    counts = {sample: 0 for sample in groups}
    with path.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, None) != RANKS:
            raise ValueError("Unexpected columns in ranks.tsv")
        for line, row in enumerate(reader, start=2):
            if len(row) != len(RANKS) or row[0] not in groups:
                raise ValueError(f"Unexpected sample or column count at rank output row {line}")
            sample = row[0]
            k = counts[sample]
            if k >= len(groups[sample]):
                raise ValueError(f"Unexpected extra rank output row {line}")
            barcode, genes, transcripts, reads = groups[sample][k]
            flag = "true" if transcripts >= minimum else "false"
            if row != [sample, str(k + 1), barcode, str(genes), str(transcripts), str(reads), flag]:
                raise ValueError(f"Barcode, rank, count or selection mismatch at rank output row {line}")
            counts[sample] = k + 1
    if any(counts[s] != len(records) for s, records in groups.items()):
        raise ValueError("Incomplete rank rows")
    return sum(counts.values())


def verify(path: Path, out: Path):
    """Verify a single pinned series. Return aggregate statistics without barcode identifiers."""
    with path.open("rb") as source:
        sha = hashlib.file_digest(source, "sha256").hexdigest()
    if PINS.get(path.name) != sha:
        raise ValueError("Unknown or changed cell metadata")
    unfiltered = path.name.startswith("GSE335423_")
    minimum = 10 if unfiltered else 0
    groups, samples, wells, above, tied, floor = _expected(path, minimum)
    _table(out / "samples.tsv", SAMPLES, samples, 1)
    _table(out / "wells.tsv", WELLS, wells, 2)
    checked = _ranks(out / "ranks.tsv", groups, minimum)
    report = {
        "status": "PASS",
        "source_sha256": sha,
        "rank_rows": checked,
        "sample_rows": len(samples),
        "well_rows": len(wells),
        "wells_by_round": [sum(r == str(i) for r, _ in wells) for i in (1, 2, 3)],
        "cells": sum(v[0] for v in samples.values()),
        "transcripts": sum(v[1] for v in samples.values()),
        "reads": sum(v[2] for v in samples.values()),
        "selection": "transcripts >= 10" if unfiltered else "as deposited",
        "exactly_10_transcripts": floor,
    }
    if unfiltered:
        if (above, tied, floor) != (110725, 4, 6564):
            raise ValueError("GSE335423 transcript tie or minimum stratum changed")
        report["global_threshold_diagnostic"] = {
            "transcripts": 5415, "above": above, "equal": tied, "at_least": above + tied,
            "reported_seurat_nuclei": 110728, "reproduced_by_global_cutoff": False,
        }
    return report
