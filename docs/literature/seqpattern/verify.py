# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline numerical and SVG checks for the cited P013 profile calculation."""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


REPO = "https://raw.githubusercontent.com/bioc/seqPattern/185849741f3b7999a886c31e77bdf9e2db943bc4/"
PINS = {
    "DESCRIPTION": (REPO + "DESCRIPTION", "450a98b55dfe26b8c9545997d35484d8e9234109c477d9fd1356cdd6ffa48a3f"),
    "PlottingMethods.R": (REPO + "R/PlottingMethods.R", "6946be31089c2f4a59164a50d8afe0bf0d5e13b168e74b3be38d80e005a66284"),
    "PlottingFunctions.R": (REPO + "R/PlottingFunctions.R", "e1ddf07d5571cb020fbca24c18592b2c24d870457635eaa01bcede7388554b7d"),
}


def check(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def number(v):
    x = float(v)
    check(math.isfinite(x), "Nonfinite coordinate")
    return x


def svg(out):
    root = ET.parse(out/"profile.svg").getroot()
    check(root.tag == "{http://www.w3.org/2000/svg}svg", "Not a standalone SVG")
    attrs = root.attrib
    left, top, width, height, xmin, xmax, ymin, ymax = (
        number(attrs["data-"+k]) for k in ("left", "top", "plot-width", "plot-height",
                                           "x-min", "x-max", "y-min", "y-max"))
    check(width > 0 and height > 0 and xmin <= 0 <= xmax and xmax > xmin and ymin == 0, "Bad SVG limits")
    series = {}
    for row in rows(out/"profile.tsv"):
        series.setdefault(row["series"], []).append((number(row["midpoint"]), number(row["frequency"])))
    peak = max(y for line in series.values() for x, y in line)
    check(math.isclose(ymax, peak*1.05 if peak else 1., rel_tol=1e-12), "Incorrect upper limit")
    lines = root.findall(".//{*}polyline")
    check([line.get("data-series") for line in lines] == list(series), "Different series order")
    checks = 0
    for line, points in zip(lines, series.values(), strict=True):
        for text, (x, y) in zip(line.get("points").split(), points, strict=True):
            px, py = map(number, text.split(","))
            check(math.isclose(px, left + width*(x-xmin)/(xmax-xmin), abs_tol=1e-6), "Incorrect x")
            check(math.isclose(py, top + height*(1-y/ymax), abs_tol=1e-6), "Incorrect y")
            checks += 1
    return checks


def by_record(root, run):
    ids = root/"records.tsv"
    ids.write_text("id\nu\nv\nw\nz\n", encoding="utf8")
    layout = root/"series.tsv"
    layout.write_text("series\tspan\nA & B\t2\nC\t1\n", encoding="utf8")
    events = root/"events.tsv"
    events.write_text("series\tid\tposition\nA & B\tu\t1\nA & B\tu\t1\nC\tw\t5\nC\tu\t2\n",
                      encoding="utf8")
    counts = root/"counts.tsv"
    counts.write_text("series\tposition\tcount\nA & B\t1\t2\nC\t5\t1\nC\t2\t1\n", encoding="utf8")
    options = ["--series", layout, "--length", "5", "--window", "3"]
    a = run("events", events, "--records", ids, *options)
    b = run("average", counts, "--population", "4", *options)
    for item in ["positions.tsv", "profile.tsv", "profile.svg"]:
        check((a/item).read_bytes() == (b/item).read_bytes(), "Report mismatch " + item)
    summary = rows(a/"records.tsv")
    check([(r["id"], int(r["total"])) for r in summary] ==
          [("u", 3), ("v", 0), ("w", 1), ("z", 0)], "Check zero records")
    detail = rows(a/"record-series.tsv")
    check([int(r["count"]) for r in detail] == [2, 1, 0, 0, 0, 1, 0, 0], "Record totals")
    return {"records": len(summary), "cells": len(detail), "zero_records": 2, "events": 4}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "jar", "java", "rscript", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location("profile_checks", Path(__file__).with_name("controls.py"))
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    record = {"jar_sha256": digest(args.jar), "upstream": {}}
    for name, (url, expected) in PINS.items():
        check(digest(args.source/name) == expected, "Restore pinned source " + name)
        record["upstream"][name] = {"url": url, "sha256": expected}
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        plots = []

        def run(op, source, *flags):
            out = root/("out-"+str(len(plots)))
            subprocess.run([args.java, "-jar", args.jar, "seqpattern", op, "--input", source,
                            "--out", out, *flags, "--no-config", "--no-log"], check=True, timeout=120)
            plots.append(svg(out))
            return out

        checkdir = root/"checks"
        checkdir.mkdir()
        record["cases"] = module.controls(args.source, checkdir, args.rscript, run)
        record["by_record"] = by_record(root, run)
        record["svg_point_counts"] = plots
    check(record["jar_sha256"] == digest(args.jar), "JAR changed during verification")
    with args.out.open("x", encoding="utf8") as f:
        json.dump(record, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify these outputs")
    main()
