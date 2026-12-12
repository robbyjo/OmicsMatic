"""Summarize chromosome-specific P046 HPRep scores using published replicate identities."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path


def rows(path):
    with path.open(encoding="utf8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def summarize(values):
    return dict(count=len(values), greater_than_0_9=sum(x > 0.9 for x in values),
                minimum=min(values), median=statistics.median(values), maximum=max(values))


def library_groups(libraries):
    roster = rows(libraries)
    labels = {r["published_library"]: r["figure_label"].rsplit("_", 1)[0] for r in roster}
    if len(roster) != 12 or Counter(labels.values()) != {"MG": 3, "vRG": 3, "oRG": 3, "OPC": 3}:
        raise ValueError("Expected 12 distinct study libraries, with three replicates per cell type")
    return labels


def read_score_table(scores, pairs, chromosomes):
    if not chromosomes or len(chromosomes) != len(set(chromosomes)):
        raise ValueError("Supply a nonempty list of distinct chromosomes")
    table = defaultdict(dict)
    score_rows = rows(scores)
    if not score_rows:
        raise ValueError("The HPRep input score table is empty")
    names = set(score_rows[0])
    if {"sample1", "sample2", "chromosome", "scc"} <= names:
        left, right, value = "sample1", "sample2", "scc"
    elif {"sample_a", "sample_b", "chromosome", "score"} <= names:
        left, right, value = "sample_a", "sample_b", "score"
    else:
        raise ValueError("Supply chromosome-specific scores.tsv from hprep score or hprep original")
    for row in score_rows:
        pair = tuple(sorted([row[left], row[right]]))
        chromosome = row["chromosome"]
        if pair not in pairs or chromosome not in chromosomes or chromosome in table[pair]:
            raise ValueError(f"Unrecognized or duplicate library-pair/chromosome record: {pair}, {chromosome}")
        score = float(row[value])
        if not math.isfinite(score) or abs(score) > 1:
            raise ValueError(f"Invalid HPRep correlation for {pair}, {chromosome}: {score}")
        table[pair][chromosome] = score
    if set(table) != pairs or any(set(group) != set(chromosomes) for group in table.values()):
        raise ValueError("Provide one score per chromosome for every one of the 66 distinct library pairs")
    return table


def compare(libraries, scores, chromosomes):
    labels = library_groups(libraries)
    pairs = set(itertools.combinations(sorted(labels), 2))
    table = read_score_table(scores, pairs, chromosomes)
    summary = {}
    for group in ("within", "between"):
        group_pairs = sorted((a, b) for a, b in pairs if (labels[a] == labels[b]) == (group == "within"))
        cell_scores = [table[p][c] for p in group_pairs for c in chromosomes]
        means = [statistics.fmean(table[p][c] for c in chromosomes) for p in group_pairs]
        summary[group] = dict(pairs=len(group_pairs), chromosome_scores=summarize(cell_scores),
                              pair_means_across_autosomes=summarize(means),
                              by_chromosome={c: summarize([table[p][c] for p in group_pairs]) for c in chromosomes})
    return dict(input_scores_sha256=hashlib.sha256(scores.read_bytes()).hexdigest(), library_count=len(labels),
                chromosomes=chromosomes, groups=summary, source_reported_cutoff=0.9,
                interpretation="Each reconstructed score is for one autosome and library pair. "
                               "The unweighted mean per pair is descriptive. The paper did not report how chromosome "
                               "scores were aggregated for its single heatmap cell per pair.",
                published_numerical_matrix_available=False)


def compare_summaries(measured, reference):
    if measured["chromosomes"] != reference["chromosomes"]:
        raise ValueError("The two score tables cover different chromosomes")
    differences = {}
    for group in ("within", "between"):
        first = measured["groups"][group]
        second = reference["groups"][group]
        if first["pairs"] != second["pairs"]:
            raise ValueError(f"Different numbers of library pairs in the {group} group")
        metrics = [(first[k], second[k]) for k in ("chromosome_scores", "pair_means_across_autosomes")]
        metrics.extend((first["by_chromosome"][c], second["by_chromosome"][c]) for c in measured["chromosomes"])
        for x, y in metrics:
            if x["count"] != y["count"] or x["greater_than_0_9"] != y["greater_than_0_9"]:
                raise ValueError(f"Different total or above-threshold count in the {group} group")
        delta = max(abs(x[k] - y[k]) for x, y in metrics for k in ("minimum", "median", "maximum"))
        if delta > 1e-10:
            raise ValueError(f"The {group} group summaries differ by {delta:g} (tolerance 1e-10)")
        differences[group] = delta
    return dict(reference_input_sha256=reference["input_scores_sha256"], absolute_tolerance=1e-10,
                chromosome_count=len(measured["chromosomes"]), all_threshold_counts_match=True,
                maximum_absolute_summary_difference=differences)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("libraries", "scores", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--chromosomes", nargs="+", required=True)
    parser.add_argument("--reference-scores", type=Path,
                        help="Check group counts and summaries against an independent score table on the same chromosomes.")
    args = parser.parse_args()
    report = compare(args.libraries, args.scores, args.chromosomes)
    if args.reference_scores:
        reference = compare(args.libraries, args.reference_scores, args.chromosomes)
        report["reference_comparison"] = compare_summaries(report, reference)
    with args.out.open("x", encoding="utf8") as destination:
        json.dump(report, destination, indent=2, allow_nan=False)
        destination.write("\n")
