"""Check HPRep anchor tables against peak coordinates and the output of find_anchor_bins.R."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def anchor_rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, None) != ["chr", "start", "end"]:
            raise ValueError(f"{path.name} requires the header chr, start, end")
        for chrom, start, end in reader:
            yield chrom, int(start), int(end)


def verify(peaks, reference, native, resolution, chromosomes):
    if resolution <= 0 or chromosomes < 1:
        raise ValueError("Resolution and chromosome count must be positive")
    spans = {f"chr{i}": [] for i in range(1, chromosomes + 1)}
    crossing = dict.fromkeys(spans, 0)
    ignored = 0
    opener = gzip.open if peaks.suffix == ".gz" else open
    with opener(peaks, "rt", encoding="utf8") as stream:
        for rownum, line in enumerate(stream, 1):
            fields = line.split("#", 1)[0].split()
            if not fields:
                continue
            if len(fields) < 3:
                raise ValueError(f"Peak BED row {rownum} has fewer than three fields")
            chrom = fields[0]
            if chrom not in spans:
                ignored += 1
                continue
            start, end = map(int, fields[1:3])
            if start < 0 or end < start:
                raise ValueError(f"Peak BED row {rownum} has invalid coordinates")
            first, last = math.floor(start / resolution), math.floor(end / resolution)
            if first != last:
                crossing[chrom] += 1
                if last - first > 2**31 - 1:
                    raise ValueError(f"Peak BED row {rownum} exceeds the original R sequence-length limit")
                if ((last - first) * resolution) / (last * resolution) < 100 * sys.float_info.epsilon:
                    last = first
            spans[chrom].append((first, last))

    counts = {}

    def expected_rows():
        for chrom, intervals in spans.items():
            last = -1
            bins = 0
            for start, end in sorted(intervals):
                for index in range(max(start, last + 1), end + 1):
                    bins += 1
                    yield chrom, index * resolution, (index + 1) * resolution
                last = max(last, end)
            counts[chrom] = dict(peaks=len(intervals), cross_bin_peaks=crossing[chrom],
                                 anchor_bins=bins)

    total = 0
    for total, (expected, upstream, actual) in enumerate(itertools.zip_longest(
            expected_rows(), anchor_rows(reference), anchor_rows(native)), 1):
        if expected != upstream or actual != expected:
            raise ValueError(f"Anchor row {total} differs. Expected {expected}, upstream {upstream}, native {actual}")
    reference_hash = sha256(reference)
    native_hash = sha256(native)
    return dict(resolution_bp=resolution, chromosomes=chromosomes, anchor_bins=total, per_chromosome=counts,
                ignored_non_autosomal_peaks=ignored, peak_file_sha256=sha256(peaks),
                original_anchor_table_sha256=reference_hash, native_anchor_table_sha256=native_hash,
                native_bytes_identical_to_original=reference_hash == native_hash)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("peaks", "reference", "native", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    for name in ("resolution", "chromosomes"):
        parser.add_argument("--" + name, type=int, required=True)
    args = parser.parse_args()
    report = verify(args.peaks, args.reference, args.native, args.resolution, args.chromosomes)
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
