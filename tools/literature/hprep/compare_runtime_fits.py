"""Compare the successful P046 observed-depth fits under two original VGAM releases."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def contacts(path):
    result = {}
    with path.open() as source:
        if source.readline().split() != ["Chr", "Bin1", "Bin2", "Obs_count", "Exp_count", "Normalized_count"]:
            raise ValueError(f"Unexpected normalization columns in {path.name}")
        for line in source:
            label, first, second, observed, expected, normalized = line.split()
            key = label, int(first), int(second)
            if key in result:
                raise ValueError(f"Repeated contact in {path.name}")
            values = int(observed), float(expected), float(normalized)
            if not all(math.isfinite(value) for value in values):
                raise ValueError(f"Undefined fitted contact in {path.name}")
            result[key] = values
    return result


def changes(root):
    modern = root / "human"
    historical = root / "human-historical"
    outcome = json.loads((modern / "normalization.json").read_bytes())
    original = json.loads((historical / "normalization.json").read_bytes())
    study = {(r["sample"], r["physical_chromosome"]) for r in original}
    if len(study) != 24 or len(original) != len(outcome) or any(r["status"] != "passed" for r in original):
        raise ValueError("Historical normalization was incomplete")
    if {(r["sample"], r["physical_chromosome"]) for r in outcome} != study:
        raise ValueError("The environments used different profiles")
    comparisons = []
    failed = []
    for row in sorted(outcome, key=lambda r: (r["physical_chromosome"], r["sample"])):
        name, chromosome = row["sample"], row["physical_chromosome"]
        if row["status"] == "failed":
            failed.append(dict(library=name, chromosome=chromosome))
            continue
        if row["status"] != "passed":
            raise ValueError(f"Unexpected status for {name}, {chromosome}")
        left = modern / chromosome / "fits" / name
        right = historical / chromosome / "fits" / name
        fit = name + ".5k.normalized.txt"
        before, after = contacts(right / fit), contacts(left / fit)
        if before.keys() != after.keys():
            raise ValueError("Fitted genomic bin pairs differ for " + name)
        if any(before[k][0] != after[k][0] for k in before):
            raise ValueError("Fitted profiles used different observed counts")
        fields = {}
        for pos, label in [(1,"expected_count"), (2,"normalized_count")]:
            diffs = [abs(after[k][pos] - before[k][pos]) for k in before]
            fields[label] = dict(maximum_absolute_difference=max(diffs),
                                 mean_absolute_difference=math.fsum(diffs)/len(diffs),
                                 changed_values=sum(diff != 0 for diff in diffs))
        criteria = name + ".5k.AIC_BIC.txt"
        with (left / criteria).open() as f, (right / criteria).open() as g:
            newer = list(csv.DictReader(f,delimiter="\t"))
            older = list(csv.DictReader(g,delimiter="\t"))
        if {r["SET"] for r in newer} != {"AND","XOR"} or len(older) != len(newer) or len(newer) != 2:
            raise ValueError("Incomplete printed fit criteria")
        rows = {r["SET"]:r for r in older}
        identical = sum(rows[r["SET"]] == r for r in newer)
        comparisons.append(dict(chromosome=chromosome,library=name,unique_bin_pairs=len(before),
                                same_observed_counts=True,identical_printed_criteria_rows=identical,**fields))
    return dict(status="PASS", comparison="Historical and modern positive-Poisson R fits on identical observed-depth inputs",
                included_successful_modern_profiles=len(comparisons), excluded_failed_modern_profiles=failed,
                matched_unique_library_bin_pairs=sum(r["unique_bin_pairs"] for r in comparisons), profiles=comparisons,
                maximum_absolute_expected_difference=max(r["expected_count"]["maximum_absolute_difference"] for r in comparisons),
                maximum_absolute_normalized_difference=max(r["normalized_count"]["maximum_absolute_difference"] for r in comparisons),
                matching_printed_criteria_rows=sum(r["identical_printed_criteria_rows"] for r in comparisons))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(changes(args.stage), indent=2, allow_nan=False))
