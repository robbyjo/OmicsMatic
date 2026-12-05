"""Independently compare the complete CELLECT original and Java gene-to-SNP tables."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path


def digest(path):
    content = hashlib.sha256()
    with path.open("rb") as source:
        while chunk := source.read(1 << 20):
            content.update(chunk)
    return content.hexdigest()


def compare(first, second, purpose):
    exact = 0
    compared = 0
    max_difference = 0.0
    axis_mismatches = 0
    rows = 0
    with gzip.open(first, "rt", newline="", encoding="utf8") as a, gzip.open(
            second, "rt", newline="", encoding="utf8") as b:
        left = csv.reader(a, delimiter="\t")
        right = csv.reader(b, delimiter="\t")
        columns = next(left)
        if columns != next(right):
            raise ValueError("Column header or order mismatches for " + purpose)
        if purpose == "variants" and columns != ["CHR", "SNP", "CM", "BP", "GENES"]:
            raise ValueError("Unexpected variant table schema")
        if purpose == "control" and columns != ["all_genes_in_dataset"]:
            raise ValueError("Unexpected control schema")
        for x, y in itertools.zip_longest(left, right):
            rows += 1
            if x is None or y is None or len(x) != len(columns) or len(y) != len(columns):
                raise ValueError(f"{purpose}: invalid, missing or extra record at {rows}")
            for n, (v, w) in enumerate(zip(x, y)):
                if purpose == "variants" and n != 2:
                    if v != w:
                        axis_mismatches += 1
                    continue
                diff = abs(float(v) - float(w))
                if not math.isfinite(diff):
                    raise ValueError(f"{purpose}: nonfinite result at row {rows}")
                compared += 1
                exact += diff == 0
                max_difference = max(max_difference, diff)
    # Historical pandas 0.24 decimal parsing and its intermediate BED serialization
    # can round a finite float. The fixture, public study ESmu and cM scale are <= 100.
    limit = {"variants": 1e-13, "control": 0.0, "annotation": 1e-14}[purpose]
    return {"rows": rows, "columns": len(columns), "numeric_values": compared,
            "numeric_exact": exact, "maximum_absolute_difference": max_difference,
            "absolute_tolerance": limit, "literal_axis_or_gene_list_disagreements": axis_mismatches,
            "passed": rows > 0 and max_difference <= limit and axis_mismatches == 0}


def bim_axis(path, table):
    n_bim = 0
    with path.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rt", encoding="utf8") as original_bim, gzip.open(
            table, "rt", encoding="utf8") as variants:
        axes = csv.DictReader(variants, delimiter="\t")
        if axes.fieldnames != ["CHR", "SNP", "CM", "BP", "GENES"]:
            raise ValueError("Invalid native variant table header")
        input_rows = (line.split() for line in original_bim if line.strip())
        for locus, target in itertools.zip_longest(input_rows, axes):
            n_bim += 1
            if (locus is None or target is None
                    or (locus[0], locus[1], int(locus[3])) != (target["CHR"], target["SNP"], int(target["BP"]))
                    or float(locus[2]) != float(target["CM"])):
                raise ValueError(f"Native variant identity, position, cM or order differs from the actual BIM at row {n_bim}")
    return n_bim


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, required=True, help="original results directory")
    parser.add_argument("--native", type=Path, required=True, help="native results directory")
    parser.add_argument("--bim", type=Path, required=True)
    parser.add_argument("--specificity", type=Path, required=True)
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--sizes", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--window-kb", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    checks = {name: compare(args.original / (name + ".tsv.gz"), args.native / (name + ".tsv.gz"), name)
              for name in ("annotation", "control", "variants")}
    if len({check["rows"] for check in checks.values()}) != 1:
        raise ValueError("A result table lost its BIM axis")
    n_bim = bim_axis(args.bim, args.native / "variants.tsv.gz")
    record = {"jar_sha256": digest(args.jar), "reference_sha256":
              {key: digest(getattr(args, key)) for key in ("specificity", "genes", "sizes", "bim")},
              "window_kb": args.window_kb, "bim_rows": n_bim, "checks": checks,
              "passed": all(check["passed"] for check in checks.values())}
    with args.out.open("x", encoding="utf8") as target:
        json.dump(record, target, indent=2)
        target.write("\n")
    if not record["passed"]:
        raise SystemExit("One or more matrices or BIM axes disagree; inspect the retained private results.")


if __name__ == "__main__":
    main()
