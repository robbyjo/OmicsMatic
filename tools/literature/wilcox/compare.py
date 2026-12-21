#!/usr/bin/env python3
"""Check one burden-table audit using decimal values and exact raw identifiers."""
import argparse
import csv
from decimal import Decimal
import itertools
import json
from pathlib import Path


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.reader(stream, delimiter="\t")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def compare(source, audit, threshold, require_r):
    check(threshold.is_finite() and 0 < threshold <= 1, "Invalid cutoff")
    rows = table(source)
    check(next(rows) == ["STUDY", "Gene", "Z_score", "pval"], "Wrong input header")
    studies, genes = {}, {}
    for name, gene, z, p in rows:
        study = studies.setdefault(name, {})
        check(gene not in study, f"Duplicate {name} {gene}")
        z, p = Decimal(z), Decimal(p)
        check(z.is_finite() and p.is_finite() and 0 <= p <= 1, f"Bad numbers for {gene}")
        study[gene] = (p < threshold, (z > 0) - (z < 0))
        genes[gene] = None
    check(len(studies) >= 2, "Supply two or more studies")
    symbols = table(audit / "symbols.tsv")
    check(next(symbols) == ["Gene", "Approved", "Suggested.Symbol"], "Wrong symbol header")
    check([row[0] for row in symbols] == list(genes), "Changed or reordered gene keys")
    fields = ["SHARED", "HIT1", "HIT2", "BOTH", "CONCORDANT"]
    expected = [["STUDY1", "STUDY2", *fields]]
    indexed = [["I", "J", *fields]]
    for (i, a), (j, b) in itertools.combinations(enumerate(studies, 1), 2):
        left, right = studies[a], studies[b]
        shared = left.keys() & right.keys()
        hits1 = {g for g in shared if left[g][0]}
        hits2 = {g for g in shared if right[g][0]}
        common = hits1 & hits2
        same = {g for g in common if left[g][1] * right[g][1] == 1}
        counts = [str(len(s)) for s in (shared, hits1, hits2, common, same)]
        expected.append([a, b, *counts])
        indexed.append([str(i), str(j), *counts])
    check(list(table(audit / "pairs.tsv")) == expected, "Java counts or study order differ")
    if require_r:
        check(list(table(audit / "audit-counts.tsv")) == indexed, "R counts or order differ")
        check("JOIN" in (audit / "audit.sql").read_text().upper(), "Missing SQL join")
    return dict(studies=len(studies), genes=len(genes), rows=sum(map(len, studies.values())),
                pairs=len(expected)-1, threshold=str(threshold), r_checked=require_r,
                joint_hits=sum(int(row[-2]) for row in expected[1:]),
                concordant=sum(int(row[-1]) for row in expected[1:]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", required=True, type=Path)
    cli.add_argument("--audit", required=True, type=Path)
    cli.add_argument("--threshold", type=Decimal, default=Decimal("0.001"))
    cli.add_argument("--require-r", action="store_true")
    args = cli.parse_args()
    try:
        print(json.dumps(compare(args.input, args.audit, args.threshold, args.require_r)))
    except (ValueError, ArithmeticError, OSError, IndexError, StopIteration) as exc:
        cli.exit(2, f"FAIL2. Check the complete input, cutoff and audit directory. {exc}\n")
