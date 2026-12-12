"""Compare original SPRINTER outputs with public P079 ground-truth study deposits."""
import argparse
import collections
import csv
import gzip
import json
import math
from pathlib import Path
import sqlite3
import tempfile


def records(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def keyed_cells(path):
    result = {}
    for row in records(path):
        key = row["CELL"]
        if not key or key in result:
            raise ValueError(f"Missing or duplicate CELL in {path}")
        result[key] = row
    return result


MISSING = {"", "NA", "NaN", "nan", "None"}


def finite(value):
    return None if value in MISSING else float(value)


def diffs():
    return {"joint_finite": 0, "missing_or_nonfinite": 0, "exact": 0, "max_absolute_difference": None,
            "sum_absolute_difference": 0.0}


def add_difference(stats, x, y):
    a, b = finite(x), finite(y)
    if a is None or b is None or not (math.isfinite(a) and math.isfinite(b)):
        stats["missing_or_nonfinite"] += 1
        return
    delta = abs(a - b)
    stats["joint_finite"] += 1
    stats["exact"] += int(delta == 0)
    stats["sum_absolute_difference"] += delta
    stats["max_absolute_difference"] = max(stats["max_absolute_difference"] or 0.0, delta)


def finish(stats):
    denom = stats["joint_finite"]
    total = stats.pop("sum_absolute_difference")
    stats["mean_absolute_difference"] = total / denom if denom else None
    return stats


def pairs(count):
    return count * (count - 1) // 2


def compare_cells(run_path, release_path):
    run, release = keyed_cells(run_path), keyed_cells(release_path)
    overlap = set(run) & set(release)
    if not overlap:
        raise ValueError("The run and release have zero CELL identifiers in common")
    confusion = collections.Counter()
    clone_joint, clone_run, clone_release = (collections.Counter() for _ in range(3))
    measures = {"TOTAL_COUNT / TOTAL_COUNT": diffs(), "PROB_G1 / PROB_G1": diffs(),
                "PVAL_COMB / PVAL_SPHASE": diffs()}
    for key in sorted(overlap):
        a, b = run[key], release[key]
        confusion[a["PREDICTED_PHASE"], b["SPRINTER_PHASE"]] += 1
        u, v = a["PREDICTED_CLONE"], b["SPRINTER_CLONE"]
        if u not in MISSING and v not in MISSING:
            clone_joint[u, v] += 1
            clone_run[u] += 1
            clone_release[v] += 1
        for name, stats in measures.items():
            x, y = name.split(" / ")
            add_difference(stats, a[x], b[y])
    total_pairs = pairs(sum(clone_joint.values()))
    both = sum(pairs(c) for c in clone_joint.values())
    run_pairs = sum(pairs(c) for c in clone_run.values())
    published_pairs = sum(pairs(c) for c in clone_release.values())
    return {
        "rerun_cells": len(run), "release_cells": len(release), "overlapping_cells": len(overlap),
        "jointly_called_phase": sum(v for (a, b), v in confusion.items() if a not in MISSING and b not in MISSING),
        "exact_phase_calls": sum(v for (a, b), v in confusion.items() if a == b and a not in MISSING),
        "agree_s_vs_non_s": sum(v for (a, b), v in confusion.items()
                                if a not in MISSING and b not in MISSING and (a == "S") == (b == "S")),
        "phase_confusion": [{"rerun": a, "published": b, "cells": v}
                            for (a, b), v in sorted(confusion.items())],
        "paired_numerics": {k: finish(v) for k, v in measures.items()},
        "numeric_columns_note": "PVAL_COMB and deposited PVAL_SPHASE are compared descriptively. "
                                "The deposit does not establish the p-value transformation.",
        "coassignment": {"jointly_assigned_cells": sum(clone_joint.values()), "pairs": total_pairs,
                         "same_clone_in_both": both, "same_only_in_rerun": run_pairs - both,
                         "same_only_in_release": published_pairs - both,
                         "different_in_both": total_pairs - run_pairs - published_pairs + both},
    }, set(run)


def interval(row):
    chrom = row["CHR"].removeprefix("chr")
    begin, end = int(row["START"]), int(row["END"])
    if not chrom or begin < 0 or end <= begin:
        raise ValueError("Invalid published or rerun chromosome interval")
    return row["CELL"], chrom, begin, end


def compare_cn(run_path, release_path, cells, scratch):
    stats = {col: diffs() for col in ("CN_TOT", "CN_CLONE")}
    # The complete released CN tables can approach a gigabyte compressed. Index the
    # usually smaller rerun on disk and compare one released row at a time.
    with tempfile.NamedTemporaryFile(prefix="sprinter-cn-", suffix=".db", dir=scratch,
                                     delete=False) as output:
        db = Path(output.name)
    try:
        conn = sqlite3.connect(db)
        try:
            conn.execute("CREATE TABLE cn(cell TEXT, chr TEXT, start INT, end INT, cn TEXT, clonecn TEXT, "
                         "seen INT DEFAULT 0, PRIMARY KEY(cell,chr,start,end)) WITHOUT ROWID")
            conn.executemany("INSERT INTO cn(cell,chr,start,end,cn,clonecn) VALUES(?,?,?,?,?,?)",
                             ((*interval(r), r["CN_TOT"], r["CN_CLONE"]) for r in records(run_path)))
            run_count = conn.execute("SELECT count(*) FROM cn").fetchone()[0]
            release_count = joint = 0
            for row in records(release_path):
                if row["CELL"] not in cells:
                    continue
                release_count += 1
                key = interval(row)
                match = conn.execute("SELECT cn,clonecn,seen FROM cn WHERE (cell,chr,start,end)=(?,?,?,?)",
                                     key).fetchone()
                if match is None:
                    continue
                if match[2]:
                    raise ValueError("Duplicate released CELL/CHR/START/END at a matched rerun bin")
                joint += 1
                conn.execute("UPDATE cn SET seen=1 WHERE (cell,chr,start,end)=(?,?,?,?)", key)
                for value, col in zip(match[:2], stats):
                    add_difference(stats[col], value, row[col])
            return {"rerun_bins": run_count, "release_bins_in_rerun_cells": release_count,
                    "exact_coordinate_matches": joint, "copy_numbers": {k: finish(v) for k, v in stats.items()}}
        finally:
            conn.close()
    finally:
        db.unlink(missing_ok=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run", required=True, type=Path, help="Successful run-original output directory")
    ap.add_argument("--released-cells", required=True, type=Path)
    ap.add_argument("--released-cn", type=Path, help="Corresponding GT/*_sprinter_cns_agg.tsv.gz")
    ap.add_argument("--scratch", type=Path, help="Temporary location for an on-disk copy-number index")
    args = ap.parse_args()
    if json.loads((args.run / "analysis-status.json").read_text())["exit_code"] != 0:
        raise ValueError("Use a successful run-original directory")
    result, cells = compare_cells(args.run / "sprinter.output.tsv.gz", args.released_cells)
    if args.released_cn:
        result["copy_number_comparison"] = compare_cn(args.run / "cn_all_corrected.tsv.gz",
                                                     args.released_cn, cells, args.scratch)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
