"""Summarize the authors' released sorted-cell experiments for P079, Figure 2a."""
import argparse
import csv
import gzip
import hashlib
import json
import statistics
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

PHASES = ("G1", "earlyS", "midS", "lateS", "G2")
METHODS = ("sprinter", "cell_cycle_classifier", "mmapd", "rtmmapd")
CELL_PHASES = {phase: phase in {"earlyS", "midS", "lateS"} for phase in PHASES}


def evaluate(table):
    counts = defaultdict(Counter)
    # A cell can be sampled again in another population.
    seen = defaultdict(set)
    truth = {}
    with gzip.open(table, "rt", encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        for row in rows:
            phase, cell = row["TRUE_PHASE"], row["CELL"]
            population, method = row["POPULATION"], row["METHOD"]
            call = row["IS-S-PHASE"]
            if not cell or not population or phase not in PHASES or method not in METHODS or call not in ("True", "False"):
                raise ValueError(f"Unexpected annotation at line {rows.line_num}")
            if truth.setdefault(cell, phase) != phase or cell in seen[population, method]:
                raise ValueError(f"Inconsistent or duplicate sorted cell at line {rows.line_num}")
            seen[population, method].add(cell)
            counts[population, method, phase][(call == "True") == CELL_PHASES[phase]] += 1
    populations = sorted({p for p, _ in seen})
    if not populations:
        raise ValueError("No resampling populations")
    for population in populations:
        for first, second in combinations(METHODS, 2):
            if seen[population, first] != seen[population, second]:
                raise ValueError(f"Methods differ in evaluated cells for population {population}")
    result = []
    for method in METHODS:
        for phase in PHASES:
            parts = [counts[p, method, phase] for p in populations]
            if any(not c for c in parts):
                raise ValueError(f"No observations for {method} in phase {phase} in one or more populations")
            fractions = [c[True] / c.total() for c in parts]
            quartiles = statistics.quantiles(fractions, n=4, method="inclusive")
            result.append(dict(method=method, sorted_phase=phase, classification_target="S" if CELL_PHASES[phase] else "non-S",
                               correct=sum(c[True] for c in parts), observations=sum(c.total() for c in parts),
                               mean_population_accuracy=statistics.mean(fractions),
                               p25=quartiles[0], median=statistics.median(fractions), p75=quartiles[2]))
    with table.open("rb") as handle:
        checksum = hashlib.file_digest(handle, "sha256").hexdigest()
    sizes = Counter(len(seen[p, METHODS[0]]) for p in populations)
    return dict(file=table.name, sha256=checksum, unique_sorted_cells=len(truth), resampling_populations=len(populations),
                populations_by_number_of_cells=dict(sorted(sizes.items())), method_observations=sum(c.total() for c in counts.values()),
                results=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gt-dir", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    datasets = {group: evaluate(args.gt_dir / (group + "_identification_exp.tsv.gz")) for group in ("diploid", "tetraploid")}
    report = dict(paper_doi="10.1038/s41588-024-01989-z", data_doi="10.5281/zenodo.13754279",
                  operation="Binary S-phase identification in released sorted HCT116 resampling tables",
                  scope="All deposited rows. Figure 2a describes 500 cells per population. The released tables contain 1,500. The plotted subset is unresolved.",
                  datasets=datasets)
    with args.out.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
