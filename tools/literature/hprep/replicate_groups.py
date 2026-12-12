"""Summarize a reconstructed P046 chromosome-level score table using the published library identities."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path


def rows(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def summarize(values):
    return dict(count=len(values), greater_than_0_9=sum(x > 0.9 for x in values),
                minimum=min(values), median=statistics.median(values), maximum=max(values))


def compare(libraries, scores, chromosomes):
    labs = {r["published_library"]:r["figure_label"].rsplit("_",1)[0] for r in rows(libraries)}
    assert len(labs)==12 and set(labs.values())=={"MG","vRG","oRG","OPC"}
    assert len(chromosomes)==len(set(chromosomes))
    pairs = {tuple(sorted(p)) for p in itertools.combinations(labs,2)}
    groups = {p:"within" if labs[p[0]]==labs[p[1]] else "between" for p in pairs}
    table = defaultdict(dict)
    for r in rows(scores):
        pair = tuple(sorted([r["sample1"],r["sample2"]]))
        chrom = r["chromosome"]
        assert pair in groups and chrom in chromosomes and chrom not in table[pair]
        x = float(r["scc"])
        assert math.isfinite(x) and -1 <= x <= 1
        table[pair][chrom] = x
    assert set(table)==pairs and all(set(v)==set(chromosomes) for v in table.values())
    summary = {}
    for group in ("within","between"):
        group_pairs = sorted(p for p in pairs if groups[p]==group)
        cell_scores = [table[p][c] for p in group_pairs for c in chromosomes]
        means = [statistics.fmean(table[p][c] for c in chromosomes) for p in group_pairs]
        summary[group] = dict(pairs=len(group_pairs),chromosome_scores=summarize(cell_scores),
                              pair_means_across_autosomes=summarize(means),
                              by_chromosome={c:summarize([table[p][c] for p in group_pairs]) for c in chromosomes})
    assert summary["within"]["pairs"]==12 and summary["between"]["pairs"]==54
    return dict(input_scores_sha256=hashlib.sha256(scores.read_bytes()).hexdigest(),library_count=len(labs),
                chromosomes=chromosomes,groups=summary,source_reported_cutoff=0.9,
                interpretation="Each reconstructed score is for one autosome and library pair. "
                               "The unweighted mean per pair is descriptive. The paper did not report how chromosome "
                               "scores were aggregated for its single heatmap cell per pair.",
                published_numerical_matrix_available=False)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("libraries","scores","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--chromosomes",nargs="+",required=True)
    a=ap.parse_args()
    report=compare(a.libraries,a.scores,a.chromosomes)
    with a.out.open("x",encoding="utf8") as dest:
        json.dump(report,dest,indent=2,allow_nan=False)
        dest.write("\n")
