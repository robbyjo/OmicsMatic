"""Count assignments in each published P055 Slide-seq confidence matrix without refitting RCTD."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile

import numpy as np


ARCHIVE_SHA = "6154b4e18e739985cdcc828ff1a76e78298313ff533ff42241fc64bbd3683a9e"
FIGURE1 = {"Ex_Rorb_Ptpn20": (35, 3140), "Ex_Ebf2_Iigp1_1": (2, 84),
           "SerEx_Fev_A2m": (6, 201), "Inh_Nrk_Kctd16": (25, 4918)}
MEMBER = re.compile(r"Mapping_Matrices/Puck_Num_(\d+)\.mapping\.(MappedCellTypes\.txt|mtx|metadata\.tsv)\.gz")


def matrix(blob):
    header, sizes, records = gzip.decompress(blob).split(b"\n", 2)
    if header != b"%%MatrixMarket matrix coordinate real general":
        raise ValueError("Unexpected Matrix Market type.")
    n, k, nz = map(int, sizes.split())
    data = np.fromstring(records, sep=" ").reshape(-1, 3)
    if data.shape != (nz, 3) or not np.isfinite(data).all():
        raise ValueError("Missing or invalid Matrix Market entries.")
    row = data[:, 0].astype(np.int64) - 1
    col = data[:, 1].astype(np.int64) - 1
    scores = data[:, 2]
    if (not np.array_equal(row + 1, data[:, 0]) or not np.array_equal(col + 1, data[:, 1])
            or row.min() < 0 or col.min() < 0 or row.max() >= n or col.max() >= k):
        raise ValueError("Invalid Matrix Market coordinate.")
    keys = col * n + row
    if not (keys[1:] > keys[:-1]).all():
        if np.unique(keys).size != nz:
            raise ValueError("A bead and cell type have multiple stored scores.")
    if (scores <= 0).any() or (scores > .5).any():
        raise ValueError("Unexpected confidence range.")
    return n, k, row, col, scores


def summarize(blob):
    n, k, row, col, scores = matrix(blob)
    counts = dict(beads=n, stored_scores=len(scores), beads_with_scores=int(np.unique(row).size))
    mapped_types = {}
    for key, mask in (("ge_0_3", scores >= .3), ("gt_0_3", scores > .3)):
        keep = np.bincount(row[mask], minlength=n)
        counts[key] = dict(assignments=int(keep.sum()), beads=int(np.count_nonzero(keep)),
                           multiple_types=int(np.count_nonzero(keep > 1)))
        mapped_types[key] = set(col[mask])
    counts["at_0_3"] = int(np.count_nonzero(scores == .3))
    return counts, k, mapped_types, np.bincount(col[scores > .3], minlength=k)


def metadata(blob):
    stream = io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(blob)), encoding="utf-8", newline="")
    rows = csv.DictReader(stream, delimiter="\t")
    ids, pucks, depths = set(), set(), set()
    for r in rows:
        if not r[""] or r[""] != r["BeadBarcode"] or r[""] in ids:
            raise ValueError("Empty, duplicated or inconsistent published bead key.")
        ids.add(r[""])
        pucks.add(r["PuckID"])
        depths.add(r["Puck_Depth"])
    if len(pucks) != 1 or len(depths) != 1:
        raise ValueError("Multiple sample identities in one matrix.")
    return dict(rows=len(ids), puck_id=pucks.pop(), depth=depths.pop())


def analyze(path):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != ARCHIVE_SHA:
            raise ValueError("Archive differs from the verified P055 study release.")
    pucks, label_order, all_types = {}, None, {"ge_0_3": set(), "gt_0_3": set()}
    with tarfile.open(path, "r|gz") as archive:
        for item in archive:
            if item.isdir() and item.name == "Mapping_Matrices":
                continue
            match = MEMBER.fullmatch(item.name)
            if not match or not item.isfile():
                raise ValueError("Unexpected archive member: " + item.name)
            puck, kind = match.groups()
            entry = pucks.setdefault(int(puck), {})
            if kind in entry:
                raise ValueError("Duplicate archive member: " + item.name)
            blob = archive.extractfile(item).read()
            if kind == "MappedCellTypes.txt":
                labels = gzip.decompress(blob).decode().splitlines()
                if len(set(labels)) != len(labels) or any("=" not in x for x in labels):
                    raise ValueError("Invalid published cell-type keys.")
                if label_order is not None and label_order != labels:
                    raise ValueError("Cell-type order differs between pucks.")
                label_order = labels
                entry[kind] = len(labels)
            elif kind == "metadata.tsv":
                entry[kind] = metadata(blob)
            else:
                counts, k, mapped, strict_by_type = summarize(blob)
                entry[kind] = (k, counts, strict_by_type)
                for boundary in all_types:
                    all_types[boundary].update(mapped[boundary])
    if len(pucks) != 101 or len(label_order) != 1937:
        raise ValueError("Unexpected number of released pucks or cluster labels.")
    names = [x.split("=", 1)[1] for x in label_order]
    if any(names.count(cell_type) != 1 for cell_type in FIGURE1):
        raise ValueError("One of the four Figure 1 example labels is ambiguous.")
    columns = {cell_type:names.index(cell_type) for cell_type in FIGURE1}
    example_counts = {cell_type:{} for cell_type in columns}
    output = []
    totals = Counter()
    thresholds = {k: Counter() for k in all_types}
    for number, entry in sorted(pucks.items()):
        k, counts, by_type = entry["mtx"]
        for cell_type, col in columns.items():
            if by_type[col]:
                example_counts[cell_type][number] = int(by_type[col])
        meta = entry["metadata.tsv"]
        if k != entry["MappedCellTypes.txt"] or counts["beads"] != meta["rows"]:
            raise ValueError(f"Published labels or metadata do not align in puck {number}.")
        output.append(dict(number=number, puck_id=meta["puck_id"], depth=meta["depth"], **counts))
        totals.update({k:v for k,v in counts.items() if isinstance(v, int)})
        for key in thresholds:
            thresholds[key].update(counts[key])
    return dict(paper="P055", doi="10.1038/s41586-023-06818-7", archive_sha256=ARCHIVE_SHA,
                source="https://docs.braincelldata.org/downloads/",
                scope="Published modified-RCTD confidence scores on the authors' matched Slide-seq bead and cell-type axes.",
                threshold_note="The Figure 1e–h caption and Figure 1b author code use strict >0.3. The inclusive boundary is also reported on the released Matrix Market decimals.",
                pucks=len(pucks), cluster_labels=len(label_order), totals=totals,
                thresholds={k:dict(cluster_labels_observed=len(all_types[k]), **thresholds[k]) for k in thresholds},
                figure_1e_to_h={name:dict(caption_arrays=arrays, caption_beads=beads,
                    released_arrays=len(example_counts[name]), released_beads=sum(example_counts[name].values()),
                    by_array=example_counts[name]) for name,(arrays,beads) in FIGURE1.items()},
                per_puck=output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a fresh receipt.")
    record = analyze(args.archive)
    with args.receipt.open("x") as out:
        json.dump(record, out, indent=2)
        out.write("\n")
