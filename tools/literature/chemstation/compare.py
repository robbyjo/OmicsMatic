#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the public GC/FID comparison in a new working directory."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

from fetch import PINS
from signals import read, check, require


def write(path, fields, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        w.writerows(rows)


def compare(java, jar, refs, dest):
    require(not dest.exists(), "Use a new --out directory")
    for name, info in PINS.items():
        require(hashlib.sha256((refs / name).read_bytes()).hexdigest() == info["sha256"],
                f"Restore pinned {name} via fetch.py")
    dest.mkdir(parents=True)
    commands = []

    def run(op, target, *args, expected=0):
        path = dest / target
        cmd = [java, "-jar", jar, "chemstation", op, *args, "--out", path, "--no-log", "--no-config"]
        p = subprocess.run(cmd, capture_output=True, timeout=180)
        require(p.returncode == expected, f"{target} failed. {p.stderr[-500:]!r}")
        commands.append((target, expected))
        if expected:
            require((b"SKIP3" if expected == 3 else b"FAIL2") in p.stderr and not list(path.glob("*.tsv")),
                    f"Missing warning or unexpected result for {target}")
        return path

    summary = {}
    for folder in sorted({(refs / n).parent for n in PINS if n.endswith(".ch")}):
        name = folder.stem
        signal = folder / "FID1A.ch"
        report = folder / ("Result.xml" if (folder / "Result.xml").exists() else "Report.TXT")
        path = run("report", name, "--signal", signal, "--report", report, "--sample", name)
        windows = dest / (name + "-isolated.tsv")
        s = check(folder, path, windows)
        summary[name] = s
        if abs(s["percent"]-100) > 0.001:
            require("denominator" in (path / "WARNINGS.md").read_text(encoding="utf-8"),
                    "A denominator warning is missing")
        if s["isolated"]:
            measured = run("integrate", name+"-integral", "--signal", signal, "--windows", windows,
                           "--sample", name)
            values = read(measured / "peaks.tsv")
            original = {p["PEAK"]: p for p in read(path / "peaks.tsv") if p["OVERLAP"] == "FALSE"}
            require(len(values) == len(original) and {r["PEAK"] for r in values} == set(original),
                    "Changed or missing isolated peak keys")
            for row in values:
                require(row["AREA"] == original[row["PEAK"]]["CHECK_AREA"], "Window integral mismatch")
            require(math.isclose(math.fsum(float(p["AREA_PERCENT"]) for p in values), 100, abs_tol=1e-10),
                    "Unexpected isolated-window area sum")

    counts = {k: sum(s[k] for s in summary.values())
              for k in ("points", "peaks", "isolated", "overlap", "untimed_values")}
    require(counts == dict(points=146152, peaks=144, isolated=124, overlap=11, untimed_values=5),
            f"Unexpected counts {counts}")
    raw = refs / "V179.D" / "FID1A.ch"
    trace = run("trace", "raw", "--signal", raw)
    require((trace / "trace.tsv").read_bytes() == (dest / "V179/trace.tsv").read_bytes(),
            "Trace differs in paired mode")
    run("report", "mismatched", "--report", refs / "V181.D/Result.xml", "--signal", raw,
        "--sample", "bad", expected=2)
    run("trace", "missing", "--signal", dest / "absent.ch", expected=3)
    invalid = dest / "overlap.tsv"
    write(invalid, ["PEAK", "START_MIN", "END_MIN", "BASE_START_PA", "BASE_END_PA"],
          [["x", 1, 2, 0, 0], ["y", 1.5, 3, 0, 0]])
    run("integrate", "bad-windows", "--signal", raw, "--windows", invalid, "--sample", "bad", expected=2)

    # Unit-response arithmetic check. These are anonymous peaks, with no assigned chemical identities.
    areas = dest / "V179" / "peaks.tsv"
    peaks = read(areas)
    columns = ["SAMPLE", "PEAK", "TRAIT", "CLASS", "MULTIPLIER"]
    labels = dest / "unit-response.tsv"
    write(labels, columns, [["V179", p["PEAK"], "peak-"+p["PEAK"], "OTHER", 1] for p in peaks])
    unit = run("profile", "unit", "--areas", areas, "--assignments", labels)
    values = read(unit / "profiles.tsv")
    require(len(values) == len(peaks), "Missing unit-response peaks")
    pct = {p["TRAIT"]: Decimal(p["VALUE"]) for p in values}
    error = max(abs(pct["peak-"+p["PEAK"]] - Decimal(p["AREA_PERCENT"])) for p in peaks)
    require(error < Decimal("0.000001"), "Area percentage mismatch")

    # Exercise all published directions with artificial numbers. Cohort summaries are never pooled as peaks.
    study = dest / "study"
    p = subprocess.run([sys.executable, "-B", Path(__file__).with_name("study.py"), "--refs", refs,
                        "--out", study], capture_output=True)
    require(p.returncode == 0, f"Paper extraction failed. {p.stderr[-500:]!r}")
    info = json.loads((study / "study.json").read_text(encoding="utf-8"))
    components = [r["TRAIT"] for r in read(study / "comparison.tsv") if r["KIND"] == "component"]
    ratios = read(study / "ratios.tsv")
    require(len(components) == 18 and len(ratios) == 15, "Unexpected study dimensions")
    amounts = {name: i for i, name in enumerate(components, 1)}
    amounts["remainder"] = 29
    fake = dest / "artificial.tsv"
    mapping = dest / "artificial-map.tsv"
    write(fake, ["SAMPLE", "PEAK", "AREA"], [["control", i, i] for i in amounts.values()])
    write(mapping, columns, [["control", i, key, "OTHER", 1] for key, i in amounts.items()])
    profile = run("profile", "directions", "--areas", fake, "--assignments", mapping,
                  "--ratios", study / "ratios.tsv")
    values = read(profile / "profiles.tsv")
    require(len(values) == 34, "Missing control values")
    results = {p["TRAIT"]: Decimal(p["VALUE"]) for p in values}
    for key, i in amounts.items():
        require(results[key] == Decimal(i) / 2, "Remainder missing from denominator")
    for r in ratios:
        target = Decimal(amounts[r["NUMERATOR"]]) / amounts[r["DENOMINATOR"]]
        require(abs(results[r["TRAIT"]] - target) < Decimal("1e-25"), "Changed ratio direction")
    result = dict(totals=counts, datasets=summary, unit_response_max_abs_pp=str(error),
                  control_ratios=len(ratios), paper_matches=info["matched"], executions=commands)
    with (dest / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        compare(args.java, args.jar, args.refs, args.out)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. {exc}. Check Java and restore inputs with fetch.py.\n")
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"FAIL2. {exc}. Discard incomplete comparisons and retry in a new directory.\n")
