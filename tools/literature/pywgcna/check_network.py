"""Compare one packaged PyWGCNA network with independent upstream adjacency and TOM tables."""
import argparse
import csv
import hashlib
import itertools
import math
from pathlib import Path
import json


def checksum(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def compare_number(actual, expected, position, tolerance):
    a, b = float(actual), float(expected)
    if math.isnan(a) and math.isnan(b):
        return None
    if not math.isfinite(a) or not math.isfinite(b) or abs(a - b) > tolerance:
        raise ValueError(f"{position}: actual {actual}, expected {expected}, tolerance {tolerance}")
    return abs(a - b)


def compare_matrix(actual, expected, tolerance):
    with actual.open(encoding="utf8", newline="") as f, expected.open(encoding="utf8", newline="") as g:
        left, right = csv.reader(f, delimiter="\t"), csv.reader(g, delimiter="\t")
        header = next(left)
        if header != next(right) or header[0] != "gene" or len(set(header[1:])) != len(header) - 1:
            raise ValueError(f"{actual.name}: gene headers differ or repeat")
        finite = undefined = 0
        largest = 0.0
        for label, a, b in itertools.zip_longest(header[1:], left, right):
            if label is None or a is None or b is None or a[0] != label or b[0] != label or len(a) != len(header) or len(b) != len(header):
                raise ValueError(f"{actual.name}: row identity or extent differs at {label}")
            for gene, x, y in zip(header[1:], a[1:], b[1:]):
                difference = compare_number(x, y, (label, gene), tolerance)
                if difference is None:
                    undefined += 1
                else:
                    finite += 1
                    largest = max(largest, difference)
    return dict(genes=len(header)-1, finite_entries=finite, matching_nan_entries=undefined,
                maximum_absolute_difference=largest, output_sha256=checksum(actual), reference_sha256=checksum(expected))


def verify(out, reference, prefix, tom_type, denominator, tolerance=1e-10):
    report = {"adjacency": compare_matrix(out / "adjacency.tsv", reference / (prefix+"-adjacency.tsv"), tolerance),
              "tom": compare_matrix(out / "tom.tsv", reference / (prefix+"-tom-"+tom_type+"-"+denominator+".tsv"), tolerance)}
    with (out/"connectivity.tsv").open(encoding="utf8", newline="") as f, (reference/(prefix+"-adjacency-after.tsv")).open(encoding="utf8", newline="") as g:
        left, right = csv.reader(f, delimiter="\t"), csv.reader(g, delimiter="\t")
        if next(left) != ["gene", "connectivity"]:
            raise ValueError("Unrecognized connectivity header")
        genes = next(right)[1:]
        maximum = 0.0
        for label, a, b in itertools.zip_longest(genes, left, right):
            if label is None or a is None or b is None or a[0] != label or b[0] != label or len(a)!=2 or len(b)!=len(genes)+1:
                raise ValueError(f"Invalid connectivity for {label}")
            degree = math.fsum(map(float, b[1:]))
            delta = compare_number(a[1], degree, label, tolerance)
            if delta is None:
                raise ValueError(f"Undefined source connectivity for {label}")
            maximum = max(maximum, delta)
    report["connectivity"] = dict(genes=len(genes), maximum_absolute_difference=maximum,
                                  reference="Row sums of the source adjacency after TOM zeroed its diagonal and undefined edges.")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("output", "reference", "report"):
        parser.add_argument("--"+arg, type=Path, required=True)
    for arg in ("prefix", "tom-type", "tom-denom"):
        parser.add_argument("--"+arg, required=True)
    args = parser.parse_args()
    result = verify(args.output, args.reference, args.prefix, args.tom_type, args.tom_denom)
    with args.report.open("x", encoding="utf8") as file:
        json.dump(result, file, indent=2, allow_nan=False)
        file.write("\n")
