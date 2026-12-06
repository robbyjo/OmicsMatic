"""Check the two reported P018 mapping stages and their public numerical evidence."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import urlopen

from openpyxl import load_workbook


CODE = "https://zenodo.org/api/records/17156454/files/singlenucleusRNASeq_2.R/content"
WORKBOOK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM13_ESM.xlsx"
SOURCES = {"code": (CODE, 191406, "14220e29c85c3079f8697835fa02add37d652319ff543ee0d5d3024425ae21d6"),
           "workbook": (WORKBOOK, 33457, "2e12d2e249c9caef10132f8fc873ebb3e7eb1f07ccac7014823f66e46ce442d4")}


def content(kind, path):
    url, size, sha = SOURCES[kind]
    if path is None:
        with urlopen(url, timeout=90) as source:
            raw = source.read(size + 1)
    else:
        raw = path.read_bytes()
    if len(raw) != size or hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError(f"Unexpected public {kind} content. Restore the recorded version before retrying.")
    return raw


def frequencies(lines, first, number):
    data = {}
    for rank, line in enumerate(lines[first - 1:first - 1 + number], start=1):
        match = re.fullmatch(r"#\s+(\d+)\s+(.+?)\s+(\d+)\s*", line)
        if not match or int(match[1]) != rank or match[2] in data:
            raise ValueError(f"Unexpected original R frequency table at line {first+rank-1}")
        data[match[2]] = int(match[3])
    return data


def audit(code, workbook):
    lines = code.decode("utf-8-sig").splitlines()
    scripts = []
    for write, read in [(324, 330), (493, 499)]:
        h5ad = re.search(r"write_h5ad\(ad, '(.+\.h5ad)'\)", lines[write - 1]).group(1)
        csv_file = re.search(r'read.csv\(file = "(.+\.csv)", skip = 4\)', lines[read - 1]).group(1)
        if "10xWholeMouseBrain(CCN20230722)_HierarchicalMapping" not in csv_file:
            raise ValueError("The reported reference or mapping mode differs")
        scripts.append({"query_basename": h5ad, "query_line": write, "result_basename": csv_file, "result_line": read})
    retained = re.findall(r'"([^"]+)"', "\n".join(lines[451:470]))
    if len(retained) != len(set(retained)) or len(retained) != 19:
        raise ValueError("The published cortical subclass filter differs")
    with io.BytesIO(workbook) as stream:
        book = load_workbook(stream, read_only=True, data_only=True)
        try:
            sheets = {s.title: {"rows": s.max_row, "columns": s.max_column} for s in book.worksheets}
        finally:
            book.close()
    if list(sheets) != ["Description", "Fig4C", "Fig4E", "Fig4G", "Fig4I", "ExtendedDataFig10A"]:
        raise ValueError("Inspect the new publisher source workbook for cell-level assignments")
    return {
        "study": "P018", "paper": "10.1038/s41586-025-09770-w", "data_accession": "GSE298814",
        "code_concept_doi": "10.5281/zenodo.15785196", "code_version_doi": "10.5281/zenodo.17156454",
        "sources": {name: {"url": url, "bytes": size, "sha256": sha} for name, (url, size, sha) in SOURCES.items()},
        "query": {"assay": "snRNA-seq", "input": "Transposed raw RNA count matrix in AnnData.X",
                  "requested_reference": "10x Whole Mouse Brain CCN20230722", "method": "Hierarchical Mapping",
                  "study_reported_mapper_release": None, "study_reported_mapping_seed": None,
                  "initial_qc": {"seurat_per_replicate_min_cells": 3, "seurat_min_features": 200, "features_strictly_between": [500, 8000],
                                 "mitochondrial_percent_strictly_below": 20, "rna_umis_strictly_below": 100000,
                                 "additional_Seurat_cluster_curation": True}, "named_jobs": scripts},
        "published_first_run_counts": {"scope": "Most frequent labels before the reported cortical subclass selection.",
            "class_script_lines": [340, 347], "class": frequencies(lines, 340, 8),
            "subclass_script_lines": [356, 380], "subclass": frequencies(lines, 356, 25)},
        "postprocessing": {"subclasses_retained_before_second_run": retained, "script_lines": [452, 470],
                           "plot_level_grouping_top_n": {"class": 8, "subclass": 25, "supertype": 59},
                           "metadata_columns_imported": ["class_name", "subclass_name", "supertype_name", "cluster_name",
                                                         "class_new", "subclass_new", "supertype_new"]},
        "limitations": ["The first export reads vc_3 at line 313 before its first assignment at line 452. The ordered initial query and barcode membership need an independent record.",
                        "The two result CSVs are named in the script. The Zenodo version lists neither query H5AD nor either output CSV as a standalone deposited file.",
                        "The script gives aggregate counts from the first run. Its second run has a different cell population.",
                        "The source workbook for Figure 4 and Extended Data Figure 10 has no per-cell mapping sheet."],
        "figure_source_workbook": sheets,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--code", type=Path, help="Restored immutable author R script. Defaults to the public versioned source.")
    parser.add_argument("--workbook", type=Path, help="Restored figure source workbook. Defaults to the public PMC source.")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--check", action="store_true", help="Verify an existing result without writing")
    arg = parser.parse_args()
    result = audit(content("code", arg.code), content("workbook", arg.workbook))
    raw = (json.dumps(result, ensure_ascii=False, indent=2) + "\n").encode()
    if arg.check:
        if arg.out.read_bytes() != raw:
            raise ValueError("The compact source metadata differs")
    else:
        with arg.out.open("xb") as output:
            output.write(raw)
    print("PASS: two mapping jobs, eight class counts, 25 subclass counts and source workbook inspected.")
