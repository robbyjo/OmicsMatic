"""Compare complete packaged HPRep results to either native-format R reference (long) or original HPRep (wide)."""
import argparse
import csv
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def put(mapping, key, value):
    if key in mapping or not math.isfinite(value):
        raise ValueError(f"Duplicate result key or nonfinite SCC at {key}")
    mapping[key] = value


def original(path, wide_chromosomes=None):
    result = {}
    with path.open() as file:
        rows = csv.reader(file, delimiter="\t")
        first = next(rows)
        if "chromosome" in first and ("scc" in first or "score" in first):
            left,right,value = ("sample1","sample2","scc") if "scc" in first else ("sample_a","sample_b","score")
            for row in csv.DictReader(file, fieldnames=first, delimiter="\t"):
                put(result, (row[left], row[right], row["chromosome"]), float(row[value]))
        else:
            def read_row(row):
                if len(row) != len(first) or len(row) <= 2:
                    raise ValueError("Unequal chromosome counts in wide reference")
                chromosomes = wide_chromosomes or [f"chr{i}" for i in range(1,len(row)-1)]
                if len(chromosomes) != len(row)-2:
                    raise ValueError("Different chromosome counts between original and scored samples")
                for chromosome, value in zip(chromosomes, row[2:]):
                    put(result, (row[0], row[1], chromosome), float(value))
            read_row(first)
            for row in rows:
                read_row(row)
    if not result:
        raise ValueError("Empty original HPRep comparison")
    return result


def verify(expected, directory, tolerance):
    with (directory / "scores.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    labels = list(dict.fromkeys(row["chromosome"] for row in rows))
    target = original(expected,labels)
    wide = original(directory / "results.tsv",labels)
    observed, metadata = {}, {}
    for row in rows:
        key = (row["sample1"], row["sample2"], row["chromosome"])
        put(observed, key, float(row["scc"]))
        metadata[key] = (int(row["informative_strata"]), int(row["retained_entries"]))
    if target.keys() != observed.keys() or observed != wide:
        raise ValueError("Different expected keys or contradictory native wide and long results")
    weighted, weights = defaultdict(list), defaultdict(list)
    counts, informative = defaultdict(int), defaultdict(int)
    distances = set()
    with (directory / "strata.tsv").open() as stream:
        for s in csv.DictReader(stream, delimiter="\t"):
            key = (s["sample1"], s["sample2"], s["chromosome"])
            stratum = (*key, int(s["distance_bp"]))
            if key not in target or stratum in distances:
                raise ValueError(f"Unexpected or duplicate stratum {stratum}")
            distances.add(stratum)
            counts[key] += int(s["retained_entries"])
            if s["weight_before_normalization"] != "NA":
                weights[key].append(float(s["weight_before_normalization"]))
            if (s["pearson"] != "NA" and s["weight_before_normalization"] != "NA"
                    and float(s["weight_before_normalization"]) > 0):
                informative[key] += 1
                weighted[key].append(float(s["pearson"]) * float(s["weight_before_normalization"]))
    for key, value in observed.items():
        denominator = math.fsum(weights[key])
        reconstructed = math.fsum(weighted[key]) / denominator if denominator else 0.0
        if abs(reconstructed - value) > tolerance or (informative[key], counts[key]) != metadata[key]:
            raise ValueError(f"Inconsistent stratum statistics at {key}")
    differences = [abs(observed[key] - value) for key, value in target.items()]
    if max(differences) > tolerance:
        raise ValueError(f"Maximum absolute difference {max(differences)} exceeds {tolerance}")
    chromosomes = {k[2] for k in target}
    results = {name: sha256(directory / name) for name in ("scores.tsv", "strata.tsv", "results.tsv")}
    return {
        "sample_pairs": len({k[:2] for k in target}), "chromosomes": len(chromosomes),
        "compared_scc": len(target), "compared_strata_reconstructions": len(distances),
        "zero_scc": sum(v == 0 for v in target.values()),
        "negative_scc": sum(v < 0 for v in target.values()),
        "original_scc_range": [min(target.values()), max(target.values())],
        "maximum_absolute_scc_difference": max(differences),
        "mean_absolute_scc_difference": statistics.mean(differences),
        "tolerance": tolerance, "original_table_sha256": sha256(expected),
        "native_table_sha256": results
    }


def compare_strata(expected, directory, tolerance):
    def key(row):
        return row["sample1"], row["sample2"], row["chromosome"], int(row["distance_bp"])
    with expected.open() as stream:
        control = {key(r): r for r in csv.DictReader(stream, delimiter="\t")}
    if not control:
        raise ValueError("No source stratum checks")
    source_pairs = {k[:3] for k in control}
    with (directory / "strata.tsv").open() as stream:
        observed = {key(r): r for r in csv.DictReader(stream,delimiter="\t") if key(r)[:3] in source_pairs}
    if observed.keys() != control.keys():
        raise ValueError("Different checked source/native distance strata")
    correlations, weights, relative = [], [], []
    for k, r in control.items():
        out = observed[k]
        if r["retained_entries"] != out["retained_entries"]:
            raise ValueError(f"Retained entry count difference at {k}")
        for field in ("pearson","weight_before_normalization"):
            if (r[field]=="NA") != (out[field]=="NA"):
                raise ValueError(f"{field} missing-value mismatch at {k}")
            if r[field]=="NA":
                continue
            value, measured = float(r[field]), float(out[field])
            delta = abs(value-measured)
            scaled = delta/max(1,abs(value))
            if not math.isfinite(delta) or scaled > tolerance:
                raise ValueError(f"{field} difference at {k}: {delta}")
            if field=="pearson":
                correlations.append(delta)
            else:
                weights.append(delta)
                relative.append(scaled)
    return {"directly_compared_strata": len(control), "maximum_absolute_pearson_error": max(correlations,default=0),
            "maximum_absolute_weight_error": max(weights,default=0), "maximum_scaled_weight_error": max(relative,default=0),
            "original_strata_sha256": sha256(expected), "tolerance": tolerance}


def tuning_trace(expected, directory, tolerance):
    with expected.open() as stream:
        source = {int(r["h"]): float(r["mean_score"]) for r in csv.DictReader(stream,delimiter="\t")}
    trial_scores = defaultdict(list)
    means = {}
    selected = set()
    with (directory / "tuning.tsv").open() as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            width = int(row["width"])
            trial_scores[width].append(float(row["scc"]))
            means[width] = float(row["mean_scc"])
            if row["selected"] == "true":
                selected.add(width)
    if selected != {max(source)-1} or means.keys() != source.keys():
        raise ValueError("Different original and native stopping point or tested widths")
    for width, scores in trial_scores.items():
        if len(scores) != 10 or abs(statistics.mean(scores)-means[width]) > tolerance:
            raise ValueError(f"Unreconciled trial scores at width {width}")
    errors = [abs(means[h] - value) for h, value in source.items()]
    if max(errors) > tolerance:
        raise ValueError(f"Original and native tuning means differ by {max(errors)}")
    return {"compared_means": len(source), "selected_width": selected.pop(),
            "max_abs_mean_difference": max(errors), "original_trace_sha256": sha256(expected)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("packaged", type=Path)
    parser.add_argument("--tolerance", type=float, default=1e-10)
    parser.add_argument("--trace", type=Path, help="Original per-width h,mean_score TSV")
    parser.add_argument("--strata", type=Path, help="Original per-distance statistics for selected pair(s)")
    args = parser.parse_args()
    result = verify(args.original, args.packaged, args.tolerance)
    if args.strata:
        result["original_strata"] = compare_strata(args.strata,args.packaged,args.tolerance)
    if args.trace:
        result["original_tuning_means"] = tuning_trace(args.trace,args.packaged,args.tolerance)
    print(json.dumps(result, indent=2, allow_nan=False))
