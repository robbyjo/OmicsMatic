#!/usr/bin/env python3
"""Verify the published P017 identity distribution from two independent files. Python 3.11+, openpyxl."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import openpyxl


def check(test, msg):
    if not test:
        raise ValueError(msg)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def histogram(data):
    result = collections.Counter()
    for value in data:
        i = int(value)
        check(0 <= i <= 100 and i == float(value), "Invalid percentage")
        result[i] += 1
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "table", "workbook", "out"):
        ap.add_argument("--"+key, type=Path, required=True)
    ap.add_argument("--java", default="java")
    args = ap.parse_args()
    sources = {"table": digest(args.table), "workbook": digest(args.workbook)}
    check(sources["table"] == "f2c256d3c64568207f47964ee36f267773850eacd623fa4f3d2f42a84e3f5cda", "Wrong Zenodo table")
    check(sources["workbook"] == "822ac2e3eb8eaa5a1d45656f33ec34bcb9eb3dfe6f9ff92de20af1de900975ed", "Wrong Fig. 1 workbook")
    with args.table.open(encoding="utf8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        check(next(rows)[4] == "id", "Unexpected field")
        stats = histogram(row[4] for row in rows)

    workbook = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
    try:
        rows = workbook["1C"].iter_rows(min_col=2, max_col=2, values_only=True)
        check(next(rows)[0] == "av_id", "Wrong sheet column")
        sheet = histogram(row[0] for row in rows if row[0] is not None)
    finally:
        workbook.close()
    check(stats == sheet, "Published sources disagree")
    n = sum(stats.values())
    total = sum(x*c for x, c in stats.items())
    check((n, total, len(stats), min(stats), max(stats)) == (404085, 25347675, 84, 17, 100), "Different distribution")
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d)/"results"
        subprocess.run([args.java, "-jar", args.jar.resolve(), "alistat", "aggregate",
                        "--input", args.table.resolve(), "--column", "id", "--out", folder, "--no-config"],
                       cwd=d, check=True, timeout=180)
        with (folder/"aggregate.tsv").open(encoding="utf8", newline="") as f:
            row, = csv.DictReader(f, delimiter="\t")
        check(row == dict(families=str(n), excluded="0", sum_pct=str(total),
                          mean_pct=str(total/n), mean_pct_1dp="62.7"), row)
        actual = (folder/"histogram.tsv").read_text(encoding="utf8").split("\n", 1)[1]
        check(actual == "".join(f"{k}\t{stats[k]}\n" for k in sorted(stats)), "Histogram mismatch")
        hist_sha = hashlib.sha256(actual.encode()).hexdigest()
    report = dict(jar_sha256=digest(args.jar), inputs=sources, paper="P017",
                  fields=["FESNov_fams_stats.tab column id","Fig. 1 sheet 1C column av_id"],
                  histogram_sha256=hist_sha, bins=len(stats), aggregate=row,
                  scope="Published integer family averages only. Family alignments and extrema were not reconstructed.")
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print(n, total, total/n, row["mean_pct_1dp"], hist_sha)


if __name__ == "__main__":
    main()
