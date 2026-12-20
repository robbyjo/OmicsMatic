# SPDX-License-Identifier: GPL-3.0-or-later
"""Round-trip the deposited combined P158 DGE, keeping the final explicit zero.

Each sublibrary here is reconstructed from the published filtered counts.
These inputs cannot independently validate upstream cell calling or alignment.
"""
from collections import Counter
import csv
import gzip
from hashlib import file_digest, sha256
from itertools import zip_longest
from pathlib import Path

MATRIX = "count_matrix.mtx"
GENES = "all_genes.csv"
CELLS = "cell_metadata.csv"
PINS = {
    MATRIX: "f2661f42992979cf1e3b3d8c5536fa18c6858d2a9d44aabd4b07bf8adcae9d21",
    GENES: "7c708a8760fb32ee09addefc0c46ff9749c2e12492249f7d30382f196117d5b9",
    CELLS: "d5748ee177ee5d592e7950212d40b7e563d85dd2c1a9e4d5ba2374fbd4cd7f8c",
}
SIZE = (82954, 32292, 119394791)
LIBRARIES = tuple(f"s{i}" for i in range(1, 9))
BANNER = b"%%MatrixMarket matrix coordinate integer general"


def _source(ref, name):
    p = ref / ("GSE299740_" + name + ".gz")
    with p.open("rb") as f:
        if file_digest(f, "sha256").hexdigest() != PINS[name]:
            raise ValueError(f"Unexpected P158 compressed input {name}")
    return p


def _prefix(i):
    return b"\n%d " % i


def _rows(stream):
    """Scan sorted MTX by complete cell rows, avoiding a Python call per entry."""
    if stream.readline().strip().lower() != BANNER.lower():
        raise ValueError("Expected an integer, general Matrix Market coordinate matrix")
    dims = next((line for line in stream if line.strip() and not line.startswith(b"%")), b"")
    if tuple(map(int, dims.split())) != SIZE:
        raise ValueError("Unexpected P158 matrix dimensions")
    data = b"\n"
    start = 0
    number = 1
    while chunk := stream.read(4 << 20):
        data = data[start:] + chunk.replace(b"\r", b"").replace(b"\t", b" ")
        start = 0
        while number < SIZE[0]:
            end = data.find(_prefix(number + 1), start)
            if end < 0:
                break
            yield number, data[start:end]
            start = end
            number += 1
        if len(data) - start > 2 << 20:
            raise ValueError(f"Missing boundary or unsorted entries at row {number}")
    last = data[start:].rstrip(b"\n")
    if number != SIZE[0] or not last.endswith(_prefix(number) + b"32292 0"):
        raise ValueError("Missing final P158 row or zero sentinel")
    yield number, last


def prepare(ref: Path, folder: Path) -> Path:
    """Reconstruct eight uncompressed inputs and return the manifest in a new folder."""
    genes = _source(ref, GENES).resolve()
    matrix = _source(ref, MATRIX)
    cells = _source(ref, CELLS)
    with gzip.open(cells, "rt", encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        bc, gc = header.index("bc_wells"), header.index("gene_count")
        groups = {sub: [] for sub in LIBRARIES}
        last = 0
        for record in reader:
            code, sep, sub = record[bc].rpartition("__")
            if not sep or sub not in groups or not code:
                raise ValueError("Missing or unknown P158 sublibrary suffix")
            if int(sub[1:]) < last:
                raise ValueError("Combined cells are not contiguous by sublibrary")
            last = int(sub[1:])
            record[bc] = code
            groups[sub].append(record)
    if sum(map(len, groups.values())) != SIZE[0] or any(not group for group in groups.values()):
        raise ValueError("Unexpected cell metadata")
    folder.mkdir()
    manifest = folder / "libraries.tsv"
    with gzip.open(matrix, "rb") as source, manifest.open("x", encoding="utf-8", newline="") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow(["sublibrary", "matrix", "genes", "cells"])
        rows = _rows(source)
        written = 0
        for sub, group in groups.items():
            part = folder / sub
            part.mkdir()
            with (part / CELLS).open("x", encoding="utf-8", newline="") as f:
                out = csv.writer(f, lineterminator="\n")
                out.writerow(header)
                out.writerows(group)
            entries = sum(int(cell[gc]) for cell in group) + int(sub == LIBRARIES[-1])
            with (part / MATRIX).open("xb") as f:
                f.write(BANNER + b"\n%d %d %d\n" % (len(group), SIZE[1], entries))
                for local, cell in enumerate(group, 1):
                    index, row = next(rows)
                    old = _prefix(index)
                    expected = int(cell[gc]) + int(index == SIZE[0])
                    if row.count(old) != expected or row.count(b"\n") != expected:
                        raise ValueError(f"Matrix and metadata disagree at cell {index}")
                    f.write(row.replace(old, _prefix(local))[1:])
                    f.write(b"\n")
                    written += expected
            writer.writerow([sub, f"{sub}/{MATRIX}", str(genes), f"{sub}/{CELLS}"])
        if written != SIZE[2] or next(rows, None) is not None:
            raise ValueError("Incomplete partition")
    return manifest


def compare(ref: Path, output: Path) -> dict:
    """Require exact parsed CSV rows and ordered MTX triples, including the zero."""
    dge = output / "all-sample" / "DGE_filtered"
    groups = Counter()
    names = set()
    for name, length in ((GENES, SIZE[1]), (CELLS, SIZE[0])):
        with gzip.open(_source(ref, name), "rt", encoding="utf-8", newline="") as source, \
                (dge / name).open("r", encoding="utf-8", newline="") as result:
            count = 0
            for a, b in zip_longest(csv.reader(source), csv.reader(result)):
                if a != b:
                    raise ValueError(f"Different {name} record {count+1}")
                if name == CELLS:
                    if not count:
                        bc = a.index("bc_wells")
                    else:
                        names.add(a[bc])
                        groups[a[bc].rsplit("__", 1)[1]] += 1
                count += 1
            if count != length + 1:
                raise ValueError(f"Wrong length for {name}")
    if len(names) != SIZE[0] or set(groups) != set(LIBRARIES):
        raise ValueError("Inconsistent cell identities or sublibrary labels")
    digest = sha256()
    entries = zeros = 0
    with gzip.open(_source(ref, MATRIX), "rb") as source, (dge / MATRIX).open("rb") as result:
        for expected, observed in zip_longest(_rows(source), _rows(result)):
            if expected != observed:
                raise ValueError(f"Different matrix triples at row {(expected or observed)[0]}")
            _, row = expected
            entries += row.count(b"\n")
            normalized = row[1:] + b"\n"
            zeros += normalized.count(b" 0\n")
            digest.update(normalized)
    if entries != SIZE[2] or zeros != 1:
        raise ValueError("Wrong entry or explicit zero count")
    return {
        "status": "PASS",
        "scope": "Recombined partitions of the same deposited filtered DGE",
        "cells": len(names), "genes": SIZE[1], "sublibrary_cells": dict(groups),
        "ordered_triples": entries, "explicit_zero_entries": zeros,
        "canonical_matrix_body_sha256": digest.hexdigest(),
    }
