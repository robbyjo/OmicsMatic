"""Compare the published P046 heatmap classes with descriptive summaries of 22 autosome scores."""
import argparse
import hashlib
import itertools
import json
import statistics
from pathlib import Path

from replicate_groups import library_groups, read_score_table, rows


def compare_figure(libraries, scores, classes, figure_receipt):
    figure = json.loads(figure_receipt.read_bytes())
    classes_sha = hashlib.sha256(classes.read_bytes()).hexdigest()
    if figure["class_tsv_sha256"] != classes_sha:
        raise ValueError("The pair-class table differs from the published-image extraction")
    labels = library_groups(libraries)
    figure_labels = {row["published_library"]: row["figure_label"] for row in rows(libraries)}
    pairs = set(itertools.combinations(sorted(labels), 2))
    chromosomes = ["chr" + str(i) for i in range(1, 23)]
    table = read_score_table(scores, pairs, chromosomes)
    summary = {}
    for method in ("mean", "median"):
        summary[method] = {group: {source: dict(above=0, below=0, equal=0)
                                   for source in ("above", "below", "indeterminate")}
                           for group in ("within", "between")}
    seen = set()
    for row in rows(classes):
        a, b = row["first_library"], row["second_library"]
        pair = tuple(sorted((a, b)))
        if pair not in pairs or pair in seen:
            raise ValueError(f"Unknown or duplicate figure pair {pair}")
        seen.add(pair)
        group = "within" if labels[a] == labels[b] else "between"
        if (row["first_label"], row["second_label"], row["group"]) != (figure_labels[a], figure_labels[b], group):
            raise ValueError(f"Figure label or group differs from the paper's library roster for {pair}")
        source = row["threshold_class"]
        if source not in ("above", "below", "indeterminate"):
            raise ValueError(f"Unknown published-image threshold class {source}")
        values = [table[pair][c] for c in chromosomes]
        for method, result in (("mean", statistics.fmean(values)), ("median", statistics.median(values))):
            category = "above" if result > 0.9 else "below" if result < 0.9 else "equal"
            summary[method][group][source][category] += 1
    if seen != pairs:
        raise ValueError("Expected one figure classification for every one of the 66 library pairs")
    return dict(paper_id="P046", figure=figure["figure"], threshold=0.9, pair_count=len(pairs),
                chromosome_count=len(chromosomes), class_tsv_sha256=classes_sha,
                scores_sha256=hashlib.sha256(scores.read_bytes()).hexdigest(),
                methods="Unweighted mean across 22 chromosome SCCs per pair, with the median as a sensitivity check.",
                counts_by_figure_class_then_reconstructed_class=summary,
                interpretation="The image supports threshold classes for a subset of pairs. "
                               "The study did not publish its numerical matrix, sampled contacts or chromosome aggregation. "
                               "The comparison uses the declared 5-kb depth-matched reconstruction.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("libraries", "scores", "classes", "figure-receipt", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    report = compare_figure(args.libraries, args.scores, args.classes, args.figure_receipt)
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
