#!/usr/bin/env python3
"""Assemble and independently check P158 non-targeting Seurat-corrected RNA counts."""
import argparse
import csv
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from original_run import sha


def write_json(path, value):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def prepare(root):
    work = root / "work"
    summary = json.loads((root / "results/combined.json").read_text())
    cells = (work / "query-cells.txt").read_text().splitlines()
    genes = (work / "query-genes.txt").read_text().splitlines()
    x, i, p = (np.fromfile(work / f"query-{field}.i32", dtype="<i4") for field in ("x", "i", "p"))
    if not (len(cells) == len(set(cells)) == summary["cells"] and
            len(genes) == len(set(genes)) == summary["combined_corrected_features"] and
            len(x) == len(i) and np.all(x >= 0)):
        raise ValueError("Unexpected corrected-count axes or values")
    counts = csr_matrix((x, i, p), shape=(len(cells), len(genes)))
    counts.check_format(full_check=True)
    if counts.count_nonzero() != summary["corrected_nonzero"]:
        raise ValueError("Corrected-count nonzero count changed during export")
    query = root / "results/query.h5ad"
    if query.exists():
        raise FileExistsError(query)
    data = anndata.AnnData(X=counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    data.write_h5ad(query, compression="gzip")
    restored = anndata.read_h5ad(query)
    if (list(restored.obs_names) != cells or list(restored.var_names) != genes or
            (restored.X != counts).nnz):
        raise ValueError("H5AD axes or corrected counts differ from the Seurat export")
    write_json(root / "results/query-audit.json", dict(cells=len(cells), genes=len(genes),
               nonzero=int(counts.count_nonzero()), query_sha256=sha(query), all_corrected_counts_verified=True))


def compare(root, jar):
    result = root / "results"
    direct, packaged = (result / label for label in ("direct", "packaged"))
    query = result / "query.h5ad"
    q = anndata.read_h5ad(query, backed="r")
    ids = set(q.obs_names)
    dmeta, pmeta = (json.loads((p / "RUN.json").read_text()) for p in (direct, packaged))
    if not (dmeta["exit"] == pmeta["exit"] == 0 and pmeta["jar_sha256"] == sha(jar) and
            dmeta["query_sha256"] == pmeta["query_sha256"] == sha(query)):
        raise ValueError("Original and packaged producer identities, query, or exits disagree")
    original, other = (json.loads((p / "mapping/mapping.json").read_bytes()) for p in (direct, packaged))
    for field in ("marker_genes", "taxonomy_tree", "n_unmapped_genes"):
        if original[field] != other[field]:
            raise ValueError("Mapper metadata differs: " + field)
    labels, second = ({r["cell_id"]: r for r in x["results"]} for x in (original, other))
    if not (len(ids) == q.n_obs == len(original["results"]) == len(other["results"]) and
            ids == labels.keys() == second.keys() and labels == second):
        raise ValueError("Cell universe, full hierarchical assignments or confidence differs")
    first_csv = sha(direct / "mapping/mapping.csv")
    if sha(packaged / "mapping/mapping.csv") != first_csv:
        raise ValueError("Original/adapter CSVs differ")
    taxonomy = original["taxonomy_tree"]
    levels = taxonomy["hierarchy"]
    expected = {(cell, level) for cell in ids for level in levels}
    seen = set()
    with (packaged / "mapping/assignments.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            cell, level = key = row["cell_id"], row["level"]
            if key not in expected or key in seen:
                raise ValueError("Unexpected or duplicated native assignment")
            seen.add(key)
            target = labels[cell][level]
            name = taxonomy["name_mapper"][level][target["assignment"]]
            numeric = ("bootstrapping_probability", "aggregate_probability", "avg_correlation")
            if (row["assignment"] != target["assignment"] or row["name"] != name.get("name", "") or
                    row["alias"] != str(name.get("alias", "")) or row["level_name"] != taxonomy["hierarchy_mapper"][level] or
                    row["directly_assigned"].lower() != str(target["directly_assigned"]).lower() or
                    any(float(row[k]) != target[k] for k in numeric)):
                raise ValueError("Native assignment or confidence differs")
    if seen != expected:
        raise ValueError("Missing native assignments")
    expected_runners = {(cell, level, rank) for cell, level in expected
                        for rank in range(1, 1 + len(labels[cell][level]["runner_up_assignment"]))}
    runners = set()
    with (packaged / "mapping/runners-up.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            cell, level, rank = key = row["cell_id"], row["level"], int(row["rank"])
            if key in runners or key not in expected_runners:
                raise ValueError("Unexpected or duplicated native runner-up")
            runners.add(key)
            item = labels[cell][level]
            if (row["assignment"] != item["runner_up_assignment"][rank - 1] or
                    float(row["probability"]) != item["runner_up_probability"][rank - 1] or
                    float(row["correlation"]) != item["runner_up_correlation"][rank - 1]):
                raise ValueError("Native runner-up differs")
    if runners != expected_runners:
        raise ValueError("Missing native runner-ups")
    results = dict(status="PASS", cells=q.n_obs, features=q.n_vars, hierarchy=levels,
        jar_sha256=pmeta["jar_sha256"], original_exit=dmeta["exit"], packaged_exit=pmeta["exit"],
        native_assignment_records=len(seen), native_runner_up_records=len(runners),
        query_sha256=pmeta["query_sha256"], csv_sha256=first_csv, all_extended_cell_results_equal=True,
        taxonomy_markers_unmapped_count_equal=True, original_and_packaged_csv_byte_equal=True,
        native_assignment_fields_and_confidence_equal=True, native_runner_ups_equal=True,
        direct_seconds=dmeta["seconds"], packaged_seconds=pmeta["seconds"],
        authors_historical_RNA_barcode_assignments_available=False)
    write_json(result / "comparison.json", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "compare"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--jar", type=Path)
    args = parser.parse_args()
    if args.mode == "prepare":
        prepare(args.root.resolve())
    else:
        if not args.jar:
            parser.error("compare requires --jar")
        compare(args.root.resolve(), args.jar.resolve())
