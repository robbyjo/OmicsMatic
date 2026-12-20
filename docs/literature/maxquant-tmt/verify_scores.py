#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline Python 3.11+ check of synthetic Andromeda rank statistics, not a search."""
import argparse
import csv
from decimal import Decimal as D, getcontext
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile


CASES = Path(__file__).resolve().with_name("score-cases.tsv")
CASES_SHA = "7834510fcd25eab39ef545510d861d7b0dd2dca1536d86ea7918a824a73aacf2"
RANKS = "case_id q n k raw_score corrected_score eligible best_score"
BEST = "case_id best_score best_q adjustment"
UNDERFLOW = {("underflow_single", 1), ("underflow_both", 1), ("underflow_both", 2),
             ("underflow_excluded_q1", 1), ("near_subnormal", 1)}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path, columns):
    with path.open(encoding="utf-8", newline="") as stream:
        table = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(next(table, None) == columns.split(), f"Unexpected {columns} header.")
        return list(table)


def exact_scores():
    # The denominator is 100**n. Sum *integers* before applying a high-precision logarithm.
    getcontext().prec = 90
    detail, best, extreme = [], [], set()
    for key, ns, ks, mass, mods, cuts, consecutive in rows(
            CASES, "case_id n k neutral_mass nonlabel_modifications missed_cleavages consecutive"):
        mod = [42, 28, 22, 16, 9, 5, 2, 0][min(int(mods), 7)]
        cleave = ["53.2", "42.1" if consecutive == "true" else "31.1", "17", "0"][min(int(cuts), 3)]
        shift = D("0.024") * (D(mass) - 600) + mod + D(cleave) - 100
        trials, hits = ns.split(","), ks.split(",")
        ranks, high, winner = [], D(0), ""
        for q, (n, k) in enumerate(zip(map(int, trials), map(int, hits), strict=True), start=1):
            x = min(q, 50)
            numerator = sum(math.comb(n, i) * x**i * (100 - x)**(n-i) for i in range(k, n+1))
            probability = D(numerator) / D(100**n)
            raw = -10 * probability.log10()
            if float(probability) == 0:
                extreme.add((key, q))
            eligible = q >= min(2, len(trials))
            if eligible and raw + shift >= high and raw + shift > 0:
                high, winner = raw + shift, str(q)
            ranks.append((key, str(q), str(n), str(k), raw, raw + shift, str(eligible).lower()))
        detail.extend(row + (high,) for row in ranks)
        best.append((key, high, winner, shift))
    require(extreme == UNDERFLOW and len(detail) == 127 and len(best) == 32, "Unexpected fixture coverage.")
    return detail, best


def compare(path, columns, expected, original=False):
    actual = rows(path, columns)
    require(len(actual) == len(expected), "Unexpected row count for " + columns)
    maxima = {}
    for values, target in zip(actual, expected, strict=True):
        key = target[0]
        for field, value, wanted in zip(columns.split(), values, target, strict=True):
            message = f"Unexpected {field} for {key}."
            if isinstance(wanted, str):
                require(value == wanted, message)
                continue
            # The published library sums ordinary double probabilities. It also repeats
            # the selected score on every row, even if that particular q was excluded.
            if original and ((field == "best_score" and key in {"underflow_single", "underflow_both"})
                             or (field != "best_score" and (key, int(target[1])) in UNDERFLOW)):
                require(value == "Infinity", message)
                continue
            number = D(value)
            require(number.is_finite(), message)
            error = abs(number - wanted)
            require(error <= D("1e-8"), message)
            maxima[field] = max(maxima.get(field, D(0)), error)
    return {field: float(error) for field, error in maxima.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path, help="New JSON report")
    parser.add_argument("--reference", type=Path, help="Optional private ScoreReference.cs output TSV")
    args = parser.parse_args()
    require(not args.out.exists() and args.out.parent.is_dir(), "Choose a new --out in an existing folder.")
    require(hashlib.sha256(CASES.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == CASES_SHA,
            "Restore the original synthetic score-cases.tsv.")
    detail, best = exact_scores()
    report = {"scope": "Synthetic rank statistics only. No peptide search, FDR or study replication.",
              "jar_sha256": sha(args.jar), "cases_sha256": sha(CASES), "verifier_sha256": sha(Path(__file__)),
              "candidates": len(best), "rank_rows": len(detail), "eligible": sum(r[6] == "true" for r in detail),
              "decimal_precision": getcontext().prec, "absolute_tolerance": 1e-8, "reference": None}
    if args.reference:
        report["reference"] = {
            "doi": "10.1021/pr101065j.s002", "sha256": sha(args.reference),
            "finite_max_abs_error": compare(args.reference, RANKS, detail, original=True),
            "infinite_best_cases": ["underflow_single", "underflow_both"]}
    with tempfile.TemporaryDirectory(prefix="andromeda-score-") as tmp:
        dest = Path(tmp) / "scored"
        cmd = [args.java, "-jar", args.jar, "maxquant-tmt", "score", "--ranks", CASES,
               "--out", dest, "--no-log", "--no-config"]
        result = subprocess.run(cmd, capture_output=True, timeout=180)
        require(result.returncode == 0, f"Java scoring failed with exit {result.returncode}.")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        require(status == {"status": "completed", "exit_code": 0}, "Check Java completion status.")
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8").lower()
        require(all(word in warnings for word in ("licensed", "skip", "extreme")), "Missing scoring warnings.")
        summary = [["candidates", str(len(best))], ["extreme_tails", str(sum(r[4] > D("3076.5") for r in detail))],
                   ["rank_rows", str(len(detail))]]
        require(sorted(rows(dest / "summary.tsv", "metric value")) == summary, "Incorrect score totals.")
        report["java_rank_max_abs_error"] = compare(dest / "ranks.tsv", RANKS, detail)
        report["java_best_max_abs_error"] = compare(dest / "best.tsv", BEST, best)
        report["double_underflow_controls"] = [
            {"case_id": row[0], "q": int(row[1]), "java_raw_score": float(row[4]), "expected": float(target[4])}
            for row, target in zip(rows(dest / "ranks.tsv", RANKS), detail, strict=True)
            if (row[0], int(row[1])) in UNDERFLOW]
        report["output_sha256"] = {name: sha(dest / name) for name in ("ranks.tsv", "best.tsv", "summary.tsv")}
    report["status"] = "PASS"
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
