# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the workbook and TSV CLI with imputeLCMD, R quantile and t.test."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from verify import check, extract, read, run

MINDET = "0def5605c82e8d432267d4a844b22f32a5ee9c955c524856ce644b61ea07681f"


def records(path):
    header, *rows = read(path)
    return [dict(zip(header, row, strict=True)) for row in rows]


def tables(folder):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.glob("*.tsv"))}


def evaluate(a, work, primary, grid):
    work.mkdir()
    extract(a.input, work)
    direct = work / "java"
    ordinary = work / "ordinary"
    via_tsv = work / "table"
    choice = [] if primary == "0.01" else ["--mindet-q", primary]
    settings = [*choice, "--mindet-grid", grid]

    def analyze(dest, *argv):
        run([a.java, "-jar", a.jar, "protein-groups", *argv, "--out", dest, "--no-log", "--no-config"])
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        check(status["exit_code"] == 0, f"Check {dest}/WARNINGS.md")

    analyze(ordinary, "p230", "--input", a.input, *choice)
    analyze(direct, "p230", "--input", a.input, *settings)
    analyze(via_tsv, "ibaq", "--input", direct / "p230.tsv", "--design", direct / "design.tsv",
            "--reference", "WT", *settings)
    hashes = tables(direct)
    check(tables(ordinary) == {k: v for k, v in hashes.items() if not k.startswith("mindet-")},
          "The grid changed ordinary output")
    check(tables(via_tsv) == {k: v for k, v in hashes.items() if k not in ("design.tsv", "p230.tsv")},
          "The TSV and workbook results differ")
    run([a.rscript, "--vanilla", Path(__file__).with_name("mindet.R"), work, a.mindet_source, primary, grid])
    checks = records(work / "r-check.tsv")
    check(len(checks) == 6, "Incomplete R comparison")
    stability = records(direct / "mindet-stability.tsv")
    statuses = {m: dict(Counter(r[m + "_status"] for r in stability)) for m in ("pooled", "welch")}
    by_group = [{k: float(v) if k == "q" else v if k in ("group", "reference") else int(v)
                 for k, v in row.items()} for row in records(direct / "mindet-summary.tsv")]
    totals = []
    for q in sorted({row["q"] for row in by_group}):
        subset = [row for row in by_group if row["q"] == q]
        check(len(subset) == 4, f"Expected four comparisons with WT for q={q}")
        totals.append(dict(q=q, **{k: sum(r[k] for r in subset) for k in subset[0]
                                   if k not in ("q", "group", "reference")}))
    return dict(primary=float(primary), totals=totals, by_group=by_group, stability=statuses,
                r_checks=checks, ordinary_tables_identical=len(tables(ordinary)),
                tsv_tables_identical=len(tables(via_tsv)), workbook_tables_sha256=hashes)


def main(a):
    check(hashlib.sha256(a.mindet_source.read_bytes()).hexdigest() == MINDET,
          "Restore the pinned impMinDet.R before running R")
    a.work.mkdir()
    report = dict(default=evaluate(a, a.work / "default", "0.01", "0,0.005,0.01,0.02,0.05,0.1"),
                  alternate=evaluate(a, a.work / "alternate", "0.05", "0.1,0,0.01"))
    with (a.work / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
    print("PASS. Both primary settings agree across the workbook, TSV and R.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "input", "rscript", "mindet-source", "work"):
        parser.add_argument("--" + name, required=True, type=Path)
    try:
        main(parser.parse_args())
    except FileNotFoundError as error:
        print("SKIP3. Restore the programs, pinned function and original workbook.", error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        print("FAIL2. Check source versions and use a fresh directory.", error, file=sys.stderr)
        sys.exit(2)
