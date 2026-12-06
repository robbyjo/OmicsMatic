#!/usr/bin/env python3
"""Prepare and map a previously called mouse control barcode set from Signac's count matrix."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import anndata
import numpy as np
import pandas as pd
from scipy.io import mmread

from original_run import MARKERS, STATS, PINS, sha


def prepare(activity, query):
    if query.exists():
        raise ValueError("Supply a fresh H5AD destination.")
    cells = (activity / "barcodes.txt").read_text().splitlines()
    genes = (activity / "genes.txt").read_text().splitlines()
    counts = mmread(activity / "gene-activity.mtx").T.tocsr()
    if counts.shape != (len(cells), len(genes)) or len(cells) != len(set(cells)) or len(genes) != len(set(genes)):
        raise ValueError("Signac barcode or gene identifiers disagree with the matrix.")
    if (counts.data < 0).any() or not np.equal(counts.data, np.floor(counts.data)).all():
        raise ValueError("Expected raw nonnegative fragment counts.")
    data = anndata.AnnData(X=counts.astype(np.int32), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    data.write_h5ad(query, compression="gzip")


def run(a):
    a.out.mkdir(parents=True, exist_ok=False)
    for key in (MARKERS, STATS):
        if sha(a.refs / key) != PINS[key]:
            raise ValueError("Allen reference SHA mismatch for " + key)
    map_symbols = a.gene_ids == "symbol"
    if a.jar:
        mapping = a.out / "mapping"
        args = ["java", "-jar", str(a.jar), "mapmycells", "map", "--python", sys.executable,
                "--query", str(a.query), "--reference", str(a.refs / STATS), "--markers", str(a.refs / MARKERS),
                "--drop-level", "CCN20230722_SUPT", "--normalization", "raw", "--processors", "4",
                "--seed", "11235813", "--bootstrap-iterations", "100", "--bootstrap-factor", "0.5",
                "--chunk-size", "10000", "--runners-up", "5", "--min-markers", "10",
                "--map-to-ensembl", str(map_symbols).lower(), "--verbose-csv", "true", "--out", str(mapping)]
    else:
        mapping = a.out / "mapping"
        mapping.mkdir()
        tmp = a.out / "tmp"
        tmp.mkdir()
        config = dict(query_path=str(a.query), extended_result_path=str(mapping / "mapping.json"),
                      csv_result_path=str(mapping / "mapping.csv"), tmp_dir=str(tmp),
                      query_markers={"serialized_lookup": str(a.refs / MARKERS)},
                      precomputed_stats={"path": str(a.refs / STATS)}, drop_level="CCN20230722_SUPT",
                      cloud_safe=False, map_to_ensembl=map_symbols, verbose_csv=True, type_assignment=dict(
                          n_processors=4, bootstrap_iteration=100, bootstrap_factor=0.5, rng_seed=11235813,
                          chunk_size=10000, n_runners_up=5, min_markers=10, normalization="raw"))
        config_path = a.out / "config.json"
        config_path.write_text(json.dumps(config, indent=2) + "\n")
        args = [sys.executable, "-m", "cell_type_mapper.cli.from_specified_markers", "--input_json", str(config_path)]
    start = time.monotonic()
    with (a.out / "command.log").open("x") as log:
        result = subprocess.run(args, stdout=log, stderr=subprocess.STDOUT,
                                env={**os.environ, "OPENBLAS_NUM_THREADS":"1", "MKL_NUM_THREADS":"1", "OMP_NUM_THREADS":"1"})
    record = dict(exit=result.returncode, seconds=time.monotonic()-start, jar_sha256=sha(a.jar) if a.jar else None,
                  query_sha256=sha(a.query), gene_ids=a.gene_ids)
    (a.out / "RUN.json").write_text(json.dumps(record, indent=2) + "\n")
    if result.returncode:
        raise ValueError(f"Mapper exited {result.returncode}; inspect {a.out}/command.log and runtime.log.")


def compare(a):
    if a.out.exists():
        raise ValueError("Use a fresh comparison receipt path.")
    direct, packaged = [json.loads((p / "mapping/mapping.json").read_bytes()) for p in (a.direct, a.packaged)]
    dm, pm = [json.loads((p / "RUN.json").read_bytes()) for p in (a.direct, a.packaged)]
    obs = anndata.read_h5ad(a.query, backed="r")
    ids = list(obs.obs_names)
    d = {row["cell_id"]:row for row in direct["results"]}
    p = {row["cell_id"]:row for row in packaged["results"]}
    inputs = json.loads((a.activity / "ACTIVITY.json").read_bytes())
    if not (dm["exit"] == pm["exit"] == 0 and pm["jar_sha256"] == sha(a.jar) and dm["query_sha256"] == pm["query_sha256"] == sha(a.query)):
        raise ValueError("Check producer exit, query, or JAR identity.")
    if not (len(ids) == len(set(ids)) == len(d) == len(p) == len(direct["results"]) == len(packaged["results"]) == inputs["barcodes"]
            and set(d) == set(p) == set(ids) and d == p):
        raise ValueError("Barcode universe, scores, runner-ups, or assignments differ.")
    if (direct["taxonomy_tree"] != packaged["taxonomy_tree"] or direct["marker_genes"] != packaged["marker_genes"]
            or sha(a.direct/"mapping/mapping.csv") != sha(a.packaged/"mapping/mapping.csv")):
        raise ValueError("Taxonomy, markers or original CSV differ.")
    levels = direct["taxonomy_tree"]["hierarchy"]
    assignments = a.packaged/"mapping/assignments.tsv"
    with assignments.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    expected_pairs = {(cell, level) for cell in ids for level in levels}
    observed_pairs = set()
    for row in rows:
        pair = (row["cell_id"], row["level"])
        if pair not in expected_pairs or pair in observed_pairs:
            raise ValueError("Unexpected or duplicate native cell-level pair.")
        observed_pairs.add(pair)
        source = d[pair[0]][pair[1]]
        if (row["assignment"] != source["assignment"] or
                row["directly_assigned"].lower() != str(source["directly_assigned"]).lower() or
                any(float(row[k]) != source[k] for k in
                    ("bootstrapping_probability", "aggregate_probability", "avg_correlation"))):
            raise ValueError("Native cell assignment, inferred status or confidence differs.")
    if observed_pairs != expected_pairs:
        raise ValueError("Missing a query barcode and taxonomy-level pair.")
    expected_runners = {(cell, level, rank) for cell, level in expected_pairs
                        for rank in range(1, 1 + len(d[cell][level]["runner_up_assignment"]))}
    observed_runners = set()
    with (a.packaged / "mapping/runners-up.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["cell_id"], row["level"], int(row["rank"]))
            if key not in expected_runners or key in observed_runners:
                raise ValueError("Unexpected or duplicate native runner-up.")
            observed_runners.add(key)
            source = d[key[0]][key[1]]
            index = key[2] - 1
            if (row["assignment"] != source["runner_up_assignment"][index] or
                    float(row["probability"]) != source["runner_up_probability"][index] or
                    float(row["correlation"]) != source["runner_up_correlation"][index]):
                raise ValueError("Runner-up assignment, rank, probability or correlation differs.")
    if observed_runners != expected_runners:
        raise ValueError("Missing a native runner-up.")
    report = dict(status="PASS", accession="GSM9045358", sample="Published non-targeting control, three pooled mouse dentate gyri",
                  scope="Descriptive annotation of released filtered control barcodes from reconstructed endogenous gene activity.",
                  limitations=["GEO identifies 4,217 retained control barcodes and their reported assignments and QC. The submitted historical H5AD, exact GTF and original gene-level activity matrix were unavailable.",
                               "Cross-modality ATAC-to-RNA assignments have no matched truth-label validation."],
                  gene_activity=inputs, query_shape=list(obs.shape), jar_sha256=sha(a.jar), input_query_sha256=sha(a.query),
                  original_exit=dm["exit"], packaged_exit=pm["exit"], hierarchy=levels, cell_level_rows=len(rows),
                  all_extended_assignment_confidence_runners_equal=True, original_and_packaged_csv_byte_equal=True,
                  native_assignment_rows_checked=True, complete_unique_cell_level_pairs_verified=True,
                  native_confidence_and_directness_equal=True, runner_up_rows=len(observed_runners),
                  native_runner_up_ranks_and_values_equal=True, reference_and_marker_sets_equal=True,
                  csv_sha256=sha(a.direct/"mapping/mapping.csv"), original_seconds=dm["seconds"], packaged_seconds=pm["seconds"])
    a.out.write_text(json.dumps(report, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True, dest="mode")
    prep = commands.add_parser("prepare")
    runner = commands.add_parser("run")
    cmp = commands.add_parser("compare")
    for cmd, names in ((prep,["activity","query"]),(runner,["query","refs","out"]),(cmp,["direct","packaged","query","jar","activity","out"])):
        for name in names:
            cmd.add_argument("--"+name, required=True, type=lambda value:Path(value).absolute())
    runner.add_argument("--gene-ids", choices=("ensembl", "symbol"), default="ensembl")
    runner.add_argument("--jar", type=lambda value:Path(value).absolute())
    a = parser.parse_args()
    if a.mode == "prepare":
        prepare(a.activity,a.query)
    elif a.mode == "run":
        run(a)
    else:
        compare(a)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as e:
        print("FAIL2: "+str(e),file=sys.stderr)
        sys.exit(2)
