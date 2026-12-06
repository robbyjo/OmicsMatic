#!/usr/bin/env python3
"""Cross-check both original Cell Ranger ATAC representations, labels and reported library metrics."""

import argparse
import csv
import hashlib
import json
import shutil
import tarfile
import tempfile
from pathlib import Path

import h5py
import numpy as np
from scipy import io, sparse


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def validate(archive, metadata, sample, output):
    targets = {
        "filtered_peak_bc_matrix.h5",
        "filtered_peak_bc_matrix/matrix.mtx",
        "filtered_peak_bc_matrix/peaks.bed",
        "filtered_peak_bc_matrix/barcodes.tsv",
        "summary.csv",
    }
    member_hashes = {}
    with tempfile.TemporaryDirectory(prefix="pycistopic-library-") as folder:
        place = Path(folder)
        with tarfile.open(archive, "r|gz") as tf:
            for entry in tf:
                key = entry.name.removeprefix("./")
                if key not in targets:
                    continue
                target = place / Path(key).name
                if not entry.isfile() or target.exists():
                    raise ValueError("Unexpected source archive layout")
                with target.open("wb") as writer:
                    shutil.copyfileobj(tf.extractfile(entry), writer, 1 << 20)
                member_hashes[key] = sha(target)
                if len(member_hashes) == len(targets):
                    break
        if set(member_hashes) != targets:
            raise ValueError("A required published matrix or label file is absent")
        with h5py.File(place / "filtered_peak_bc_matrix.h5") as h:
            node = h["matrix"]
            counts = sparse.csc_matrix(
                (node["data"][:], node["indices"][:], node["indptr"][:]),
                shape=tuple(node["shape"][:]),
            )
            cells = list(node["barcodes"].asstr()[:])
            regions = list(node["features/id"].asstr()[:])
            genome = set(node["features/genome"].asstr()[:])
            if genome != {"GRCh38"} or set(
                node["features/feature_type"].asstr()[:]
            ) != {"Peaks"}:
                raise ValueError("Unexpected assembly or assay")
        market = io.mmread(place / "matrix.mtx").tocsc()
        bed = []
        for line in (place / "peaks.bed").read_text().splitlines():
            chrom, start, end = line.split("\t")[:3]
            bed.append(f"{chrom}:{start}-{end}")
        if cells != (place / "barcodes.tsv").read_text().splitlines() or regions != bed:
            raise ValueError("Independent archive label arrays differ")
        if market.shape != counts.shape or (market != counts).nnz != 0:
            raise ValueError("Original H5 and Matrix Market peak counts differ")
        with (place / "summary.csv").open() as stream:
            row = next(csv.DictReader(stream))
        if int(row["Estimated number of cells"]) != len(cells) or int(
            row["Number of peaks"]
        ) != len(regions):
            raise ValueError("Original summary metrics differ from matrix dimensions")
        with metadata.open() as stream:
            annotated = [
                r["cell"].split("#")[-1]
                for r in csv.DictReader(stream)
                if r["Sample"] == sample
            ]
        common = set(cells).intersection(annotated)
        evidence = {
            "sample": sample,
            "archive_bytes": archive.stat().st_size,
            "archive_sha256": sha(archive),
            "reported_pipeline": row["Pipeline version"],
            "regions": len(regions),
            "barcodes": len(cells),
            "matrix_nonzero": counts.nnz,
            "total_peak_counts": int(counts.sum(dtype=np.int64)),
            "region_and_cell_labels_equal": True,
            "all_count_differences": 0,
            "author_summary_dimensions_exact": True,
            "released_ArchR_annotated_barcodes": len(annotated),
            "annotated_in_filtered_matrix": len(common),
            "annotated_outside_filtered_matrix": len(set(annotated) - common),
            "source_member_sha256": member_hashes,
            "status": "PASS",
        }
    output.write_text(json.dumps(evidence, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "metadata", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--sample", required=True)
    options = p.parse_args()
    validate(options.archive, options.metadata, options.sample, options.output)
