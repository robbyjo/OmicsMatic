#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packed-data scans with PLINK 1.9 and independent exact enumeration."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess

from control import RUNS, exact, panel
from prepare import BUILDS


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def execute(folder, command, name):
    run = subprocess.run(list(map(str, command)), cwd=folder, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=180, check=False)
    (folder / (name + ".log.txt")).write_bytes(run.stdout)
    require(run.returncode == 0, f"{name} returned {run.returncode} in {folder.name}. Check {name}.log.txt")


def missing(path):
    lines = [line.split() for line in path.read_text().splitlines() if line.strip()]
    require(lines[0] == "CHR SNP F_MISS_A F_MISS_U P".split(), f"Bad header in {path}")
    return lines[1:]


def options(run):
    args = []
    if run.mid:
        args.extend(["--midp", "true"])
    if run.zero:
        args.extend(["--binary-coding", "0/1"])
    if run.allow:
        args.extend(["--allow-no-sex", "true"])
    if run.tests > 1:
        args.extend(["--bonferroni-tests", str(run.tests)])
    if run.cutoff:
        args.extend(["--min-missingness-p", run.cutoff])
    if run.gap:
        args.extend(["--max-missingness-gap", run.gap])
    if run.cutoff or run.gap:
        args.extend(["--write-bed", "true"])
    return args + ["--pfilter", run.report]


def check_run(run, java, jar, originals, out):
    d = out / run.key
    d.mkdir()
    variants = panel(run, d / "panel")
    result = d / "java"
    execute(d, [java, "-jar", jar, "plink-tools", "--task", "test-missing",
                "--bfile", "panel", "--out", "java", "--no-log", "--no-config", *options(run)], "native")
    with (result / "variants.tsv").open(encoding="utf8") as handle:
        ledger = list(csv.DictReader(handle, delimiter="\t"))
    statuses = Counter()
    kept = bytearray([0x6c, 0x1b, 1])
    kept_bim = []
    expected = []
    max_p = max_log = 0.
    edges = []
    for i, (variant, row) in enumerate(zip(variants, ledger, strict=True), 1):
        chrom, snp, a, b, n, m, bins, line = variant
        key = run.key + "/" + snp
        require((row["SNP"], int(row["CHR"]), int(row["BIM_ROW"]), int(row["BP"])) == (snp, chrom, i, i), key)
        require([int(row[c]) for c in ("CASE_MISSING", "CONTROL_MISSING", "CASE_TOTAL", "CONTROL_TOTAL")]
                == [a, b, n, m], key + " counts")
        require(float(row["F_MISS_A"]) == a/n and float(row["F_MISS_U"]) == b/m, key + " rates")
        gap = abs(Fraction(a, n) - Fraction(b, m))
        require(math.isclose(float(row["ABS_GAP"]), float(gap), rel_tol=1e-15), key + " gap")
        fail_p = False
        fail_gap = bool(run.gap) and gap > Fraction(run.gap)
        if a+b in (0, n+m):
            state = "NO_MISSING" if a+b == 0 else "ALL_MISSING"
            require(all(row[k] == "NA" for k in ("P", "LOG_P", "ADJUSTED_P")), key + " untested")
        else:
            p, log_p = exact(a, b, n, m, run.mid)
            adjusted = min(1, p * run.tests)
            state = "OK" if float(p) else "UNDERFLOW"
            delta = abs(float(row["P"]) - float(p))
            log_error = abs(float(row["LOG_P"]) - log_p)
            require(math.isclose(float(row["P"]), float(p), rel_tol=5e-12) and log_error < 1e-10,
                    key + " exact P")
            require(math.isclose(float(row["ADJUSTED_P"]), float(adjusted), rel_tol=5e-12), key + " correction")
            max_p, max_log = max(max_p, delta), max(max_log, log_error)
            fail_p = bool(run.cutoff) and adjusted < Fraction(run.cutoff)
            if p <= Fraction(run.report):
                expected.append((str(chrom), snp, a/n, b/m, float(p)))
            if b == 0 and a <= 45 and not run.mixed:
                edges.append(dict(case_missing=a, p=float(p), adjusted=float(adjusted), gap=float(gap),
                                  excluded=fail_p or fail_gap))
        statuses[state] += 1
        require(row["STATUS"] == state, key + " status")
        for field, decision in [("EXCLUDE", fail_p or fail_gap), ("FAIL_P", fail_p), ("FAIL_GAP", fail_gap)]:
            require(row[field] == str(decision).lower(), key + " " + field)
        if not (fail_p or fail_gap):
            kept.extend(bins)
            kept_bim.append(line)

    if run.cutoff or run.gap:
        require((result / "filtered.bed").read_bytes() == kept, run.key + " filtered BED")
        require((result / "filtered.bim").read_bytes() == "".join(kept_bim).encode(), run.key + " filtered BIM")
        require(digest(result / "filtered.fam") == digest(d / "panel.fam"), run.key + " FAM samples")
    refs = {"java": result / "plink.missing"}
    for date in BUILDS:
        exe = originals / date / "plink.exe"
        args = ["--test-missing"]
        if run.mid:
            args += ["midp"]
        if run.allow:
            args += ["--allow-no-sex"]
        if run.zero:
            args += ["--1"]
        execute(d, [exe, "--bfile", "panel", *args, "--pfilter", run.report,
                    "--threads", 1, "--memory", 64, "--out", date], date)
        refs[date] = d / (date + ".missing")
    for name, path in refs.items():
        for actual, truth in zip(missing(path), expected, strict=True):
            require(actual[:2] == list(truth[:2]), run.key + "/" + name + " variant order")
            for field, value in zip(actual[2:], truth[2:], strict=True):
                if name == "java":
                    ok = math.isclose(float(field), value, rel_tol=5e-12)
                else:
                    # Upstream g4 reports four significant digits, including the tie boundary.
                    unit = 10.0**(math.floor(math.log10(value))-3) if value else 0.
                    ok = abs(float(field) - value) <= unit * .500001
                require(ok, f"{run.key}/{name}/{actual[1]} expected {value}, found {field}")
    return dict(name=run.key, case_design=run.cases, control_design=run.controls, native_options=options(run),
                variants=len(variants), reported=len(expected), statuses=dict(statuses),
                excluded=len(variants)-len(kept_bim), maximum_absolute_p_error=max_p,
                maximum_absolute_log_p_error=max_log, original_reports={k: digest(p) for k, p in refs.items()},
                files={f.name: digest(f) for f in sorted(result.iterdir()) if f.suffix in
                       (".tsv", ".missing", ".bed", ".bim", ".fam", ".md")},
                first_excluded_case_only=next((x for x in edges if x["excluded"]), None),
                case_only=edges)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink", "out"):
        parser.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Specify a fresh destination")
    for date, (_, binary) in BUILDS.items():
        exe = args.plink / date / "plink.exe"
        if not exe.is_file() or digest(exe) != binary:
            parser.exit(3, "SKIP3. Supply the two pinned builds from prepare.py to compare PLINK results.\n")
    args.out.mkdir(parents=True)
    results = []
    for run in RUNS:
        check = check_run(run, args.java, args.jar, args.plink, args.out)
        results.append(check)
        print(run.key, check["variants"], check["reported"], check["excluded"], flush=True)
    with (args.out / "comparison.json").open("x", encoding="utf8") as handle:
        json.dump(dict(synthetic=True, runs=results,
                       builds={date: v[1] for date, v in BUILDS.items()}), handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
