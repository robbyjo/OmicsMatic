#!/usr/bin/env python3
"""Validate packaged OmicsMatic clone summaries against the P079 authors' public tables."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import statistics
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def equal_number(actual, expected):
    return actual == expected or (math.isnan(actual) and math.isnan(expected))


def validate_scope(jar, java, source, output_dir, clone_column):
    options = ["--clone-column", clone_column]
    command = [java, "-jar", str(jar), "sprinter", "clone-proliferation", "--input", str(source),
               "--out", str(output_dir), *options]
    completed = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    output_dir.parent.joinpath(output_dir.name + ".log").write_text(completed.stdout, encoding="utf-8")
    completed.check_returncode()
    result = output_dir / "clone-proliferation.tsv"

    observed = {}
    for record in rows(result):
        key = record["SAMPLE"], record["CLONE"]
        if key in observed:
            raise ValueError("Repeated group in packaged output")
        observed[key] = record
    truth = defaultdict(Counter)
    exclusions = Counter()
    seen = set()
    for cell in rows(source):
        sample = cell.get("SAMPLE", cell.get("TUMOUR", ""))
        cell_key = sample, cell["CELL"]
        if cell_key in seen:
            raise ValueError("Repeated cell within sample in study source")
        seen.add(cell_key)
        phase, clone = cell["SPRINTER_PHASE"], cell[clone_column]
        if not clone:
            exclusions["missing_clone_" + phase] += 1
        elif phase in ("G1", "S", "G2"):
            truth[sample, clone][phase] += 1
        else:
            raise ValueError("Unexpected assigned phase in author release")
    if truth.keys() != observed.keys():
        raise ValueError("Group coverage differs")
    totals = Counter()
    finite = infinite = undefined = 0
    for key, phases in truth.items():
        n = sum(phases.values())
        totals.update(phases)
        s, g2 = phases["S"], phases["G2"]
        counts = [n, phases["G1"], s, g2]
        if [int(observed[key][k]) for k in ("N_CELLS", "N_G1", "N_S", "N_G2")] != counts:
            raise ValueError("Counts differ")
        ratio = g2 / s if s else (math.inf if g2 else math.nan)
        fractions = [s / n, g2 / n, (s + g2) / n, ratio]
        for column, expected in zip(("S_FRACTION", "G2_FRACTION", "S_G2_FRACTION", "G2_S_RATIO"), fractions):
            if not equal_number(float(observed[key][column]), expected):
                raise ValueError("Packaged numeric value differs for " + column)
        finite += math.isfinite(ratio)
        infinite += math.isinf(ratio)
        undefined += math.isnan(ratio)
    manifest = {}
    for line in (output_dir / "manifest.yaml").read_text(encoding="utf-8").splitlines():
        key, separator, value = line.partition(":")
        if separator:
            manifest[key.strip()] = value.strip().strip("'\\\"")
    expected_manifest = dict(input_cells=len(seen), included_cells=sum(totals.values()),
                             unassigned_cells=sum(exclusions.values()), unclassified_assigned_cells=0,
                             sample_clone_groups=len(truth))
    if any(int(manifest[key]) != expected for key, expected in expected_manifest.items()):
        raise ValueError("Packaged manifest disagrees on assignment, phase or denominator count")
    summary = dict(input_cells=len(seen), included_cells=sum(totals.values()), excluded=dict(exclusions),
                   counts=dict(totals), groups=len(truth), count_fields_verified=4 * len(truth),
                   fraction_and_ratio_fields_verified=4 * len(truth), ratio_finite=finite,
                   ratio_infinite=infinite, ratio_undefined=undefined, sha256=sha256(result))
    return observed, summary


def lung_comparison(source, observed):
    bootstrap = defaultdict(list)
    for row in rows(source / "NSCLC/sprinter_sfractions_bootstrap.tsv.gz"):
        bootstrap[row["SAMPLE"], row["SPRINTER_CLONE"]].append(row)
    deviations = []
    for key, repeats in bootstrap.items():
        group = observed[key]
        if {int(r["NUM_CELLS"]) for r in repeats} != {int(group["N_CELLS"])}:
            raise ValueError("NSCLC bootstrap source group size differs")
        if sorted(int(r["BOOTSTRAP_REPEAT"]) for r in repeats) != list(range(300)):
            raise ValueError("Incomplete NSCLC bootstrap series")
        mean = statistics.mean(float(r["SPHASE_FRACTION"]) for r in repeats)
        deviations.append(abs(mean - float(group["S_FRACTION"])))
    # In this release clone 1 is the normal diploid clone. Figure 3 excludes normal and unassigned cells.
    tumor_cells = sum(int(r["N_CELLS"]) for (_, clone), r in observed.items() if clone != "1.0")
    primary = sum(int(r["N_CELLS"]) for (sample, clone), r in observed.items()
                  if clone != "1.0" and sample.startswith("T1R"))
    return dict(compared_groups=len(bootstrap), repeats_per_group=300, exact_group_sizes=len(bootstrap),
                mean_absolute_observed_minus_bootstrap_mean=statistics.mean(deviations),
                maximum_absolute_observed_minus_bootstrap_mean=max(deviations),
                figure3_tumor_cells=tumor_cells, figure3_primary_cells=primary,
                figure3_metastatic_cells=tumor_cells - primary)


def tumor_comparison(source, observed):
    bootstrap = defaultdict(list)
    seen = set()
    repeated = 0
    for row in rows(source / "TNBC_HGSC/sprinter_bootstrap.tsv.gz"):
        key = row["TUMOUR"], row["MERGED_CLONE"]
        if int(observed[key]["N_CELLS"]) != int(row["SIZE_CLONE"]):
            raise ValueError("TNBC or HGSC bootstrap source group size differs")
        trial = key + (row["BOOTSTRAP_REPEAT"],)
        repeated += trial in seen
        seen.add(trial)
        s, g2 = int(row["S_CELLS"]), int(row["G2_CELLS"])
        if s:
            bootstrap[key].append(g2 / s)
    if observed.keys() != bootstrap.keys():
        raise ValueError("Missing bootstrap clone")
    exact = 0
    max_error = 0.
    for row in rows(source / "TNBC_HGSC/G2overS_HRD_analysis.tsv.gz"):
        key = row["TUMOUR"], row["MERGED_CLONE"]
        diff = abs(statistics.median(bootstrap[key]) - float(row["G2/S-FRAC"]))
        if diff > 1e-12:
            raise ValueError("Reported G2/S ratio differs from median of released bootstrap ratios")
        exact += 1
        max_error = max(max_error, diff)
    return dict(compared_groups=len(bootstrap), exact_group_sizes=len(bootstrap),
                bootstrap_rows=len(seen) + repeated, repeated_tumor_clone_repeat_keys=repeated,
                published_ratio_rows_within_tolerance=exact, maximum_published_ratio_error=max_error,
                absolute_tolerance=1e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--tables", type=Path, required=True, help="Extracted Zenodo sprinter_data folder")
    parser.add_argument("--out", type=Path, required=True, help="New private study results directory")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    scopes = [
        ("diploid", "GT/diploid_sprinter_inf.tsv.gz", "SPRINTER_CLONE"),
        ("tetraploid", "GT/tetraploid_sprinter_inf.tsv.gz", "SPRINTER_CLONE"),
        ("lung", "NSCLC/sprinter_inf.tsv.gz", "SPRINTER_CLONE"),
    ]
    for subset, suffix in (("all", ""), ("selected", "_selected")):
        for level, clone in (("merged", "MERGED_CLONE"), ("per_library", "SPRINTER_PERLIB_CLONE")):
            scopes.append((f"tnbc_hgsc_{subset}_{level}", f"TNBC_HGSC/sprinter_inf{suffix}.tsv.gz", clone))
    report = {"paper": "P079", "operation": "sprinter clone-proliferation", "jar_sha256": sha256(args.jar),
              "dataset": "10.5281/zenodo.13754279", "study_scopes": {}}
    for name, filename, clone in scopes:
        source = args.tables / filename
        observed, rec = validate_scope(args.jar, args.java, source, args.out / name, clone)
        rec.update(source=filename, input_sha256=sha256(source), clone_column=clone)
        report["study_scopes"][name] = rec
        if name == "lung":
            report["nsclc_figure_comparison"] = lung_comparison(args.tables, observed)
        if name == "tnbc_hgsc_all_merged":
            report["tnbc_hgsc_figure_comparison"] = tumor_comparison(args.tables, observed)
    (args.out / "aggregate.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
