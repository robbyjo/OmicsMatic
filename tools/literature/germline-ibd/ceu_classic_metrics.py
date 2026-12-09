"""Check classic GERMLINE output using marker coordinates and diploid genotypes."""
from collections import Counter
from pathlib import Path

from ceu_discordance import BITS, PEOPLE, checksum


def marker_map(path):
    by_bp = {}
    rows = []
    for line in path.read_text().splitlines():
        chrom, marker, value, pos = line.split()
        bp = int(pos)
        if chrom != "22" or bp in by_bp:
            raise ValueError("Expected a single chromosome and unique physical positions")
        by_bp[bp] = len(rows)
        rows.append((marker, float(value)))
    return by_bp, rows


def ped_alleles(path, n):
    people = {}
    for line in path.read_text().splitlines():
        family, name, _, _, _, _, *alleles = line.split()
        if len(alleles) != n * 2 or (family, name) in people:
            raise ValueError("Unexpected number of alleles or repeated ID")
        people[family, name] = (alleles[::2], alleles[1::2])
    return people


def union_length(intervals):
    total = 0.0
    end = float("-inf")
    for lo, hi in sorted(intervals):
        if hi > max(lo, end):
            total += hi - max(lo, end)
        end = max(end, hi)
    return total


def tract_metrics(intervals, truth):
    lo, hi = truth["start_cm"], truth["end_cm"]
    result = {}
    for threshold in (1, 4, 8, 12):
        keep = [(a, b) for a, b, printed in intervals if printed >= threshold]
        overlaps = [(max(lo, a), min(hi, b)) for a, b in keep if min(hi, b) > max(lo, a)]
        covered = union_length(overlaps)
        result[str(threshold)] = {
            "focal_calls": len(keep), "overlapping_calls": len(overlaps),
            "covered_cm": covered, "fraction": covered / (hi - lo),
            "longest_single_call_fraction": max((b-a for a, b in overlaps), default=0.0) / (hi-lo),
            "called_cm_outside_copied_tract": union_length(keep) - covered}
    return result


def examine(path, people, coords, markers, truth, hom, het):
    focal = []
    counts = Counter()
    max_error = 0.0
    for line in path.read_text().splitlines():
        row = tuple(line.split())
        if len(row) != 15:
            raise ValueError("Expected 15 output fields: " + line)
        f1, i1, f2, i2, chrom, start, end, rs1, rs2, nmark, length, unit, diff, h1, h2 = row
        left, right = coords[int(start)], coords[int(end)]
        first, lo = markers[left]
        last, hi = markers[right]
        if (first, last, chrom, unit) != (rs1, rs2, "22", "cM") or lo <= 0 or hi <= lo:
            raise ValueError("Invalid endpoints, map or units: " + line)
        residual = abs((hi - lo) - float(length))
        max_error = max(max_error, residual)
        if residual > 0.00052:
            raise ValueError("Length inconsistent with reported endpoints: " + line)
        n = int(nmark)
        if left % BITS or n < 1 or min(left + n, len(markers)) != right + 1:
            raise ValueError("Unexpected reported marker count: " + line)
        # The release reports genotype diagnostics over its matched slices.
        # It may print a finer terminal endpoint after the final matched slice.
        stop = min(((right + 1) // BITS) * BITS, ((len(markers)-1) // BITS) * BITS)
        if stop <= left:
            raise ValueError("Missing full seed slice: " + line)
        a, b = people[f1, i1]
        c, d = people[f2, i2]
        opposite = sum(a[j] == b[j] and c[j] == d[j] and a[j] != c[j] for j in range(left, stop))
        if int(diff) != opposite:
            raise ValueError("Opposing-homozygote count differs from PED genotypes: " + line)
        for x, y, printed in ((a, b, h1), (c, d, h2)):
            heterozygotes = sum(x[j] != y[j] for j in range(stop - BITS, stop))
            if int(printed) != int(heterozygotes <= hom + het):
                raise ValueError("Last-slice homozygosity flag differs from PED genotypes: " + line)
        if {i1, i2} == set(PEOPLE[:2]):
            focal.append((lo, hi, float(length)))
        counts[row] += 1
    return counts, {"rows": sum(counts.values()), "sha256": checksum(Path(path)),
                    "max_cm_rounding_residual": max_error, "copied_tract": tract_metrics(focal, truth)}
