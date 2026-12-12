#!/usr/bin/env python3
"""Check NSCLC release membership and per-cell versus consensus CN calls across all deposited bins."""
import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path


def records(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as src:
        yield from csv.DictReader(src, delimiter="\t")


def audit(tables):
    annotations = {(row["SAMPLE"], row["CELL"]): row["SPRINTER_CLONE"]
                   for row in records(tables / "sprinter_inf.tsv.gz")}
    loci = {}
    consensus = {}
    for r in records(tables / "cntable_clones.tsv.gz"):
        region = r["CHR"], r["START"], r["END"]
        locus = loci.setdefault(region, len(loci))
        sample = r["SAMPLE"]
        clone = r["CLONE"].removeprefix(sample + "_")
        key = sample, clone, locus
        if key in consensus:
            raise ValueError("Duplicate clone and locus in consensus table")
        consensus[key] = int(r["CN_TOT"])
    full = (1 << len(loci)) - 1
    covered = {}
    declared_clone = {}
    missing_annotations = set()
    mismatched = set()
    excluded = set()
    inconsistent = set()
    clone1 = Counter()
    compared = matched = total = 0
    with gzip.open(tables / "cntable_cells.tsv.gz", "rt", encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t")
        if next(reader) != "SAMPLE SPRINTER_CLONE CELL CHR START END CN_TOT".split():
            raise ValueError("Unexpected release column order")
        for sample, clone, cell, chrom, start, end, cn_value in reader:
            key = sample, cell
            if key not in annotations:
                missing_annotations.add(key)
            elif not annotations[key] and clone == "excluded":
                excluded.add(key)
            elif annotations[key] != clone:
                mismatched.add(key)
            first = declared_clone.setdefault(key, clone)
            if first != clone:
                inconsistent.add(key)
            cell_clone = clone.removesuffix(".0")
            locus = loci[chrom, start, end]
            bit = 1 << locus
            old = covered.get(key, 0)
            if old & bit:
                raise ValueError("Repeated genomic interval for a cell")
            covered[key] = old | bit
            cn = int(cn_value) if cn_value else None
            expected = consensus.get((sample, cell_clone, locus))
            if expected is not None:
                compared += 1
                matched += expected == cn
            if clone == "1.0":
                clone1[cn] += 1
            total += 1
    incomplete = sum(covered[k] != full for k in covered)
    if incomplete:
        raise ValueError("Released cells have incomplete genomic intervals")
    included = {key for key in covered if annotations.get(key) not in (None, "", "1.0")}
    primary = sum(sample.startswith("T1R") for sample, cell in included)
    tumor = len(included)
    return dict(cells=len(covered), bins_per_cell=len(loci), rows=total, fully_covered_cells=len(covered),
                cells_matching_assigned_clone=len(covered) - len(missing_annotations | mismatched | excluded),
                cells_blank_annotation_and_cn_excluded=len(excluded),
                cells_absent_from_annotations=len(missing_annotations), cells_with_discordant_clone=len(mismatched),
                cells_with_differing_clone_by_bin=len(inconsistent), published_sample_clone_consensus_profiles=
                len({(s, c) for s, c, _ in consensus}), cell_bins_with_consensus=compared,
                cell_bins_matching_consensus=matched, fraction_matching_consensus=matched / compared,
                cell_bins_without_published_group_consensus=total - compared,
                clone1_bins=sum(clone1.values()), clone1_diploid_bins=clone1[2],
                figure3_non_clone1_cells=tumor, figure3_primary_cells=primary, figure3_metastatic_cells=tumor - primary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nsclc", required=True, type=Path, help="Public NSCLC table directory")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    report = audit(args.nsclc)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
