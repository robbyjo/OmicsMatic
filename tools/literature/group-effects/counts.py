# SPDX-License-Identifier: GPL-3.0-or-later
"""R033 ST7 sensitivity check. Keep full-count and inferred-count tables separate."""
import csv
import hashlib
import json
from pathlib import Path
import sys


def infer(bounds, errors):
    """Solve n_i * SE_i^2 = constant subject to integer cluster-size bounds."""
    anchor = min(range(len(bounds)), key=bounds.__getitem__)
    solutions = []
    for n in range(1, bounds[anchor]+1):
        raw = [n*(errors[anchor]/se)**2 for se in errors]
        counts = [round(v) for v in raw]
        error = max(abs(v-c) for v, c in zip(raw, counts))
        if error <= 1e-7 and all(1 <= c <= b for c, b in zip(counts, bounds)):
            solutions.append((counts, error))
    if len(solutions) != 1:
        raise ValueError(f"Expected one feasible count vector, found {len(solutions)}")
    return solutions[0]


def prepare(source, dest):
    if hashlib.sha256(source.read_bytes()).hexdigest() != (
            "37f1dd1964a23729621ec69b9acde4d9746a597c83b6382e5eac72df4f1bac89"):
        raise ValueError("Check the output of study.py against the expected full-count table")
    with source.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    groups = {}
    for r in rows:
        groups.setdefault(r["stratum"], []).append(r)
    report = {}
    for trait, block in groups.items():
        # The coefficient estimates and reported probabilities never enter infer().
        vector, deviation = infer([int(r["n"]) for r in block], [float(r["se"]) for r in block])
        for row, n in zip(block, vector):
            row["n"] = n
        report[trait] = {"counts": vector, "df": sum(vector)-len(vector), "max_rounding_error": deviation}
    with dest.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return {"traits": report, "order": [r["group"] for r in next(iter(groups.values()))],
            "sha256": hashlib.sha256(dest.read_bytes()).hexdigest(),
            "assumption": "One residual variance per trait in an unweighted model of disjoint group means.",
            "status": "Inferred counts only. Original per-trait records and missingness are unverified."}


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Use counts.py full.tsv NEW_INFERRED.tsv")
    try:
        result = prepare(Path(sys.argv[1]), Path(sys.argv[2]))
    except FileNotFoundError as error:
        print(f"SKIP3. Run study.py first and check the destination directory. {error}", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError) as error:
        print(f"FAIL2. Check the source, count assumptions and destination. {error}", file=sys.stderr)
        sys.exit(2)
    print("WARNING. " + result["status"], file=sys.stderr)
    print(json.dumps(result, indent=2))
