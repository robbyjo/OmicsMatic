"""Combine independently verified original SAW comparisons, retaining the actual producer of every case."""
import argparse
import hashlib
import json
from pathlib import Path


EXPECTED = {"map", "count", "bin", "cells", "segment", "tissue-masked",
            "tissue-expression", "tissue-dnb", "registration"}


def read(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def tissue_stats(path):
    rows = {}
    for line in path.read_text().splitlines():
        if line.startswith("binSize="):
            break
        if ": " in line:
            key, value = line.split(": ", 1)
            rows[key] = value.strip()
    for field in ("MID_counts", "Total_gene_type", "Reads_under_tissue", "Fraction_reads_in_spots_under_tissue"):
        if field not in rows:
            raise ValueError("Missing original tissue statistic " + field)
    return rows


def run(args):
    runtime = read(args.runtime)
    final = sha(args.jar)
    cases = {}
    for path in args.case:
        record = read(path)
        name = record["case"]
        if name not in EXPECTED or name in cases:
            raise ValueError("Unknown or repeated scientific case " + name)
        if record["status"] != "PASS" or record["direct_exit"] != 0 or record["packaged_exit"] != 0:
            raise ValueError("Incomplete scientific comparison in " + name)
        if record["image_manifest_sha256"] != runtime["image_manifest_sha256"]:
            raise ValueError("A test used a different original image")
        cases[name] = record
    if set(cases) != EXPECTED or cases["registration"]["jar_sha256"] != final:
        raise ValueError("All nine comparisons and the final registration producer are required")
    count_source = args.work / "lane-direct/results/02.count"
    summary, = count_source.glob("*.bam.summary.stat")
    source = summary.read_text().splitlines()
    qc = dict(zip(source[1].split("\t"), source[2].split("\t")))
    cid_file = args.work / "lane-direct/results/00.mapping/V350195543_L01.CIDMap.stat"
    cid = {}
    keep = {"unique_CID_in_mask", "unique_CID_in_fq", "total_reads", "CID_mapped_reads",
            "CID_exactly_mapped_reads", "CID_mapped_reads_with_mismatch"}
    for line in cid_file.read_text().splitlines():
        if ":" in line:
            key, value = (part.strip() for part in line.split(":", 1))
            if key in keep:
                cid[key] = int(value.split()[0])
    if set(cid) != keep:
        raise ValueError("Incomplete original CID metrics")
    dnb = read(args.work / "matching-lane-final/source.json")
    statistics = {key:tissue_stats(args.work / dirname / "tissuecut.stat") for key, dirname in (
        ("tissue-masked", "tissue-masked-without-dnb"), ("tissue-expression", "tissue-expression-without-dnb"),
        ("tissue-dnb", "matched-dnb-direct"))}
    result = {"status":"PASS", "jar_sha256":final, "source_commit":runtime["source"]["7.0.1"]["commit"],
              "image_manifest_sha256":runtime["image_manifest_sha256"], "cases":cases,
              "original_lane_cid":cid, "original_lane_qc":qc, "original_matched_DNB_input":dnb, "original_tissue_statistics":statistics,
              "scope":"200,000 genuine mouse kidney read pairs, whole-chip microscopy registration, bounded kidney expression/cells and a human registered ssDNA slide region. Full unrelated human raw read pipelines and whole-chip joint cell inference are outside this comparison."}
    with args.out.open("x") as output:
        json.dump(result, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("runtime", "jar", "work", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--case", type=Path, action="append", required=True)
    run(parser.parse_args())
