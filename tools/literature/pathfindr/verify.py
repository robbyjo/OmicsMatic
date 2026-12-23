#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare ordered pathfindR 1.6.4 R and OmicsMatic results on identical search outputs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(folder, filename, original=False):
    with (folder / (filename + ".tsv")).open(encoding="utf-8-sig", newline="") as f:
        records = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE if original else csv.QUOTE_MINIMAL)
        fields = records.fieldnames
        require(fields and len(fields) == len(set(fields)), "Check header in " + filename)
        data = list(records)
        require(all(None not in row and None not in row.values() for row in data), "Malformed " + filename)
        return data


NUMERIC = {"P_VALUE", "CHANGE", "Fold_Enrichment", "p_value", "adj_p", "lowest_p", "highest_p",
           "support", "score", "occurrence", "iteration"}
COLUMNS = {
    "processed": "old_GENE GENE CHANGE P_VALUE",
    "filtered": "iteration score genes",
    "iterations": "iteration ID Fold_Enrichment p_value adj_p non_Signif_Snw_Genes support",
    "summary": "ID Term_Description Fold_Enrichment occurrence support lowest_p highest_p "
               "Up_regulated Down_regulated non_Signif_Snw_Genes",
}


def retained(folder):
    """Validate raw network order and reconstruct the exact list passed to the test."""
    scored = table(folder, "networks")
    filters = iter(table(folder, "filters"))
    selected = []
    member = 0
    iteration = 0
    for row in scored:
        current = int(row["iteration"])
        if current != iteration:
            require(current == iteration + 1, "Missing iteration")
            iteration, member = current, 0
        if row["score"] == row["genes"] == "NA":
            require(member == 0, "Unexpected empty marker")
            member = -1
            continue
        member += 1
        v = next(filters, None)
        require(v and member > 0 and member == int(v["network"]) and v["iteration"] == row["iteration"]
                and float(v["score"]) == float(row["score"]) and v["retained"] in ("true", "false"),
                "Inconsistent network filter table")
        if v["retained"] == "true":
            selected.append(dict(row, genes=row["genes"].replace("%2C", ",").replace("%25", "%")))
    require(next(filters, None) is None, "Trailing filter rows")
    return selected, iteration


def compare(reference, candidate):
    status, = table(reference, "status", True)
    require(json.loads((candidate / "analysis-status.json").read_text())["exit_code"] == 0, "Analysis failed")
    chosen, n = retained(candidate)
    require(n > 0 and n == int(status["iterations"]) and len(chosen) == int(status["retained"]),
            "Iteration or retained count mismatch")
    result = {"search_iterations": n, "reference_status": status["status"], "rows": {},
              "max_relative_error": {}, "numeric_comparisons": 0}
    for name, columns in COLUMNS.items():
        a = table(reference, name, True)
        b = chosen if name == "filtered" else table(candidate, name)
        require(len(a) == len(b), f"{name} count {len(a)} versus {len(b)}")
        result["rows"][name] = len(a)
        for i, (original, observed) in enumerate(zip(a, b), 1):
            for col in columns.split():
                x, y = original[col], observed[col]
                message = f"{name} row {i} field {col} differs"
                if col not in NUMERIC:
                    require(x == y, message)
                    continue
                x, y = float(x), float(y)
                if col == "Fold_Enrichment" and math.isnan(x) and math.isnan(y):
                    continue
                require(math.isfinite(x) and math.isfinite(y), message)
                error = abs(x - y) / abs(x) if x else abs(y)
                require(error <= 1e-10 and (x != 0 or y == 0), message)
                errors = result["max_relative_error"]
                errors[col] = max(errors.get(col, 0.0), error)
                result["numeric_comparisons"] += 1
    require(result["rows"]["summary"] == int(status["summary_rows"]), "Summary row count")
    result["network_sha256"] = hashlib.sha256((candidate / "networks.tsv").read_bytes()).hexdigest()
    return result


def published(tables, condition, candidate):
    """Separate comparison to the published table. Agreement is not a prerequisite."""
    import study
    _, [(book, meta)] = study.members(tables, study.TABLES, [study.S12])
    original = [r for r in study.sheet(book, meta, study.S12_HEADER) if r["condition"] == condition]
    actual = table(candidate, "summary")
    a = {r["ID"]: r for r in original}
    b = {r["ID"]: r for r in actual}
    require(a and len(a) == len(original) and len(b) == len(actual), "Check condition and term IDs")
    common = a.keys() & b.keys()
    return {"published": len(a), "candidate": len(b), "common": len(common),
            "published_only": len(a) - len(common), "candidate_only": len(b) - len(common),
            "lowest_p_agree_relative_1e_6": sum(math.isclose(float(a[k]["lowest_p"]), float(b[k]["lowest_p"]),
                                                            rel_tol=1e-6) for k in common),
            "original_run_reproduced": False}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--candidate", type=Path, required=True)
    p.add_argument("--tables", type=Path)
    p.add_argument("--condition")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        require(bool(args.tables) == bool(args.condition), "Use both --tables and --condition or neither")
        report = compare(args.reference, args.candidate)
        if args.tables:
            report["S12"] = published(args.tables, args.condition, args.candidate)
        with args.out.open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")
    except FileNotFoundError as exc:
        print("SKIP3. Restore required files or output parent.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, OSError, csv.Error) as exc:
        print("FAIL2. Check input versions, network identity and output path.", exc, file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
