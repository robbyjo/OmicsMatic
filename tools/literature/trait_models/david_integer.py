"""Audit EASE, Fisher and point-mass probabilities with exact integer arithmetic."""
import argparse
import csv
from functools import lru_cache
import json
import math
from pathlib import Path


@lru_cache(maxsize=4096)
def probability(total, hits, draws, threshold):
    """Return upper tail and the mass at threshold, rounding only the final ratios."""
    lower, upper = max(0, hits + draws - total), min(hits, draws)
    if not 0 <= draws <= total or not 0 <= hits <= total or not lower <= threshold <= upper:
        raise ValueError("Invalid contingency table or unsupported threshold")
    denominator = math.comb(total, draws)
    weight = math.comb(hits, lower) * math.comb(total - hits, draws - lower)
    tail = denominator
    for x in range(lower, threshold):
        tail -= weight
        weight, residue = divmod(weight * (hits - x) * (draws - x),
                                 (x + 1) * (total - hits - draws + x + 1))
        if residue:
            raise ArithmeticError("Nonintegral hypergeometric weight")
    if not 0 < weight <= tail <= denominator:
        raise ArithmeticError("Invalid probability numerator")
    return tail / denominator, weight / denominator


def chart(path):
    errors = {"ease_p": 0.0, "fisher_p": 0.0, "jackknife_mass_p": 0.0}
    totals = 0
    with path.open(encoding="utf8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            a, n, k, m = (int(row[field]) for field in ("count", "list_total", "pop_hits", "pop_total"))
            ease, point = probability(m, k, n - 1, a - 1)
            fisher, _ = probability(m, k, n, a)
            for col, expected in [("ease_p", ease), ("fisher_p", fisher), ("jackknife_mass_p", point)]:
                observed = float(row[col])
                if not math.isclose(observed, expected, rel_tol=1e-8, abs_tol=1e-300):
                    raise ValueError(f"{path} row {totals + 1} differs in {col} by {observed - expected}")
                errors[col] = max(errors[col], abs(observed - expected))
            totals += 1
    return {"rows": totals, "max_absolute_error": errors}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("replay", type=Path)
    args = p.parse_args()
    src = args.replay
    groups = ["ddg2p", "dnw", "denovo_novel", "no-trios_novel"]
    results = {"P098": chart(src / "P098/packaged/rescore/chart.tsv")}
    for name in groups:
        results["P103/" + name] = chart(src / "P103/native" / name / "chart.tsv")
    if [v["rows"] for v in results.values()] != [362, 976, 433, 157, 112]:
        raise ValueError("The published study projections changed. Recheck all workbooks.")
    if load_status(src / "runtime-check.json")["missing_rscript_exit"] != 3:
        raise ValueError("Missing runtime did not skip as required.")
    result = {"tables": results, "distinct_per_table": 2040, "probabilities_checked": 6120}
    with (src / "integer-check.json").open("x", encoding="utf8") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")


def load_status(path):
    return json.loads(path.read_text(encoding="utf8"))


if __name__ == "__main__":
    main()
