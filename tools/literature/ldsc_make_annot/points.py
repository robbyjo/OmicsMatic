#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check every P023 membership bit by counting unmerged starts and ends independently."""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path


def audit(folder, checks):
    starts, ends = defaultdict(list), defaultdict(list)
    with (folder / "K562_ATAC_ENCODE_forUse.hg19.bed").open(encoding="ascii") as intervals:
        for line in intervals:
            key, start, end, score = line.split()
            if not key.startswith("chr") or float(score) != 1 or not 0 <= int(start) < int(end):
                raise ValueError("Unexpected P023 BED row")
            starts[key].append(int(start))
            ends[key].append(int(end))
    markers = negative = changed = 0
    for i in range(1, 23):
        a, b = sorted(starts[f"chr{i}"]), sorted(ends[f"chr{i}"])
        one = bytearray(b"ANNOT\n")
        point = bytearray(b"ANNOT\n")
        with (folder / f"1000G.EUR.QC.{i}.bim").open(encoding="ascii") as panel:
            for line in panel:
                chrom, _, cm, position, _, _ = line.split()
                if chrom != str(i):
                    raise ValueError(f"Unexpected chromosome in panel {i}")
                p = int(position)
                finished = bisect_left(b, p)
                # Starts strictly below p cover [p-1,p). The paper's zero-width
                # convention admits starts at p as well. Ends below p are past.
                standard = bisect_left(a, p) > finished
                study = bisect_right(a, p) > finished
                one.extend(b"1\n" if standard else b"0\n")
                point.extend(b"1\n" if study else b"0\n")
                markers += 1
                negative += float(cm) < 0
                changed += standard != study
        for key, values in (("one-base", one), ("p023-point", point)):
            row = checks["p023"][key]["chromosomes"][i - 1]
            if row["chromosome"] != i or sha256(values).hexdigest() != row["thin_sha256"]:
                raise ValueError(f"Ordered membership mismatch for {key} on chromosome {i}")
    return dict(variants=markers, assignments=2 * markers, different_at_boundary=changed,
                negative_cm_rows=negative, matching_files=44)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p023", type=Path, required=True)
    parser.add_argument("--checks", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.p023, json.loads(args.checks.read_bytes()))))
