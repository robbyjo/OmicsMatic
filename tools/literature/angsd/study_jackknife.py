"""Compare Method 1 jackknife standard errors against independent binomial score roots."""
import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from native_analytic import score_optimum
from study_empirical import PATTERN


def evaluate(folder):
    with (folder / "estimate/sites.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    manifest = (folder / "estimate/manifest.yaml").read_text()
    for key in ("informative_windows", "ml_jackknife_sites"):
        value = re.search(r"\b" + key + r":\s*(\d+)\b", manifest)
        if value is None or int(value.group(1)) != len(rows):
            raise ValueError("This check requires all informative sites in the native ML jackknife")
    omissions = Counter()
    totals = defaultdict(lambda: [0, 0])
    flank_depth = flank_errors = 0
    for row in rows:
        depth, errors, flanks, mismatches = (int(row[key]) for key in (
            "snp_depth", "snp_nonmajor", "flank_depth", "flank_nonmajor"))
        frequency = float(row["nonmajor_frequency"])
        omissions[depth, errors, frequency, flanks, mismatches] += 1
        totals[frequency][0] += depth
        totals[frequency][1] += errors
        flank_depth += flanks
        flank_errors += mismatches
    if len(rows) < 2:
        raise ValueError("Leave-one-out verification needs two or more informative sites")
    with (folder / "estimate/results.tsv").open() as stream:
        native = {row["likelihood"]: float(row["SE_ML"]) for row in csv.DictReader(stream, delimiter="\t")
                  if row["method"] == "1"}
    original = {row[1]: float(row[-1]) for row in re.findall(PATTERN, (folder / "fixed.log").read_text())
                if row[0] == "1"}
    errors = {"upstream": [], "native": []}
    for likelihood in ("old_llh", "new_llh"):
        roots = []
        for (omit_depth, omit_errors, omit_f, omit_fd, omit_fe), count in omissions.items():
            epsilon = (flank_errors - omit_fe) / (flank_depth - omit_fd)
            grouped = []
            for f, (n, e) in totals.items():
                if f == omit_f:
                    n -= omit_depth
                    e -= omit_errors
                if n:
                    grouped.append((n, e, f))
            root = score_optimum(grouped, epsilon, likelihood == "new_llh")
            roots.append((count, root))
        mean = math.fsum(k * x for k, x in roots) / len(rows)
        se = math.sqrt((len(rows) - 1) / len(rows) * math.fsum(k * (x - mean) ** 2 for k, x in roots))
        if not math.isfinite(se) or se <= 0:
            raise ValueError("The control does not have a finite positive score-based standard error")
        for label, value in (("upstream", original[likelihood]), ("native", native[likelihood])):
            if not math.isfinite(value):
                raise ValueError("A reported standard error is undefined")
            errors[label].append(abs(value - se) / se)
    return {
        "quantity": "Method 1 leave-one-site-out maximum-likelihood standard error for both likelihoods",
        "method": "Group equal allele frequencies, omit each site in turn, recompute flank error, and solve the binomial score equation by bisection. Identical omissions carry their original multiplicities in the jackknife variance.",
        "comparison_count_per_implementation": 2,
        "maximum_relative_difference_from_score_root": {key: max(values) for key, values in errors.items()},
        "scope": "Numerical diagnostic on one multi-window human study control. The predeclared comparison against the original displayed output is recorded separately."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Qualification directory with estimate/ and fixed.log")
    args = parser.parse_args()
    print(json.dumps(evaluate(args.folder), indent=2, allow_nan=False))
