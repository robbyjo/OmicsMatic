#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged OmicsMatic with the independent Seurat features.R outputs."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def selection(records):
    ranked = sorted((int(r["rank"]), r["feature"]) for r in records if r["rank"] != "NA")
    require([i for i, _ in ranked] == list(range(1, len(ranked) + 1)), "Broken rank sequence")
    require(len(set(g for _, g in ranked)) == len(ranked), "Duplicate selected ID")
    return [g for _, g in ranked]


def compare(a, b):
    require(len(a) == len(b), "Different selection sizes")
    return dict(selected=len(a), shared=len(set(a) & set(b)), positions_changed=sum(x != y for x, y in zip(a, b)),
                reference_only=sorted(set(a) - set(b)), candidate_only=sorted(set(b) - set(a)))


def verify(args):
    root = args.reference.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir()
    cases = table(root / "cases.tsv")
    pools = table(root / "integration.tsv")
    require([r["case"] for r in cases] == ["full", "part1", "part2", "part3", "small", "smallclip"],
            "Expected all six VST cases")
    require([r["case"] for r in pools] == ["pooled", "tied"], "Missing integration cases")
    summary = dict(reference={r["key"]: r["value"] for r in table(root / "reference.tsv")},
                   vst={}, integration={})
    require(summary["reference"]["Seurat"] == "5.6.0", "Check the Seurat version")

    def run(op, name, *options):
        dest = out / name
        subprocess.run([args.java, "-Xmx2g", "-jar", args.jar, "seurat-groups", op, *options,
                        "--out", dest, "--no-log", "--no-config"], check=True)
        require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0, name)
        require(not any((dest / p).exists() for p in ("work", "trend", "canonical")), "Scratch files leaked")
        return dest

    modes = {"native": []}
    if args.rscript:
        modes["r_trend"] = ["--rscript", args.rscript.resolve(strict=True)]
    for case in cases:
        name = case["case"]
        source = root / name
        ref = table(source / "statistics.tsv")
        chosen = selection(ref)
        require(len(chosen) == int(case["nfeatures"]) and len(ref) == int(case["features"]), name)
        for mode, options in modes.items():
            label = mode + "-" + name
            dest = run("vst", label, "--matrix", source / "matrix.mtx", "--genes", source / "genes.tsv",
                       "--cells", source / "cells.tsv", "--nfeatures", case["nfeatures"], "--span", case["span"],
                       "--clip", case["clip"], *options)
            actual = table(dest / "statistics.tsv")
            result = selection(actual)
            require(selection(table(dest / "features.tsv")) == result, label + " inconsistent ranks")
            require([r["feature"] for r in actual] == [r["feature"] for r in ref], label + " feature order")
            diff = compare(chosen, result)
            diff.update(features=len(actual), cells=int(case["cells"]), max_relative_error={})
            for field in ("mean", "variance", "variance_expected", "variance_standardized"):
                max_error = 0.0
                for expected, observed in zip(ref, actual):
                    x, y = float(expected[field]), float(observed[field])
                    require(math.isfinite(x) and math.isfinite(y), label + " non-finite value")
                    error = abs(x - y) / abs(x) if x else abs(y)
                    max_error = max(max_error, error)
                diff["max_relative_error"][field] = max_error
                tolerance = 0 if mode == "r_trend" or field in ("mean", "variance") else 1.e-9
                require(max_error <= tolerance, f"{label} {field} error {max_error}")
            if mode == "r_trend":
                require(result == chosen, label + " R trend rank mismatch")
            else:
                require("RANK SENSITIVITY" in (dest / "WARNINGS.md").read_text(), "Expected rank warning")
            summary["vst"][label] = diff

    for pool in pools:
        name = pool["case"]
        ref = selection(table(root / name / "features.tsv"))
        require(len(ref) == int(pool["nfeatures"]), name)
        for mode in (["supplied", *modes] if name == "pooled" else ["supplied"]):
            label = mode + "-" + name
            files = out / (label + ".tsv")
            sets = pool["datasets"].split(",")
            require(sets == (["part1", "part2", "part3"] if name == "pooled"
                             else ["custom1", "custom2", "custom3", "custom4"]), "Check datasets")
            inputs = {k: (root / k if mode == "supplied" else out / (mode + "-" + k))
                      / "statistics.tsv" for k in sets}
            with files.open("x", encoding="utf-8", newline="") as f:
                writer = csv.writer(f, delimiter="\t", lineterminator="\n")
                writer.writerow(["dataset", "statistics"])
                writer.writerows(inputs.items())
            dest = run("integration-features", label, "--datasets", files, "--nfeatures", pool["nfeatures"])
            result = selection(table(dest / "features.tsv"))
            candidates = table(dest / "candidates.tsv")
            require(selection(candidates) == result, label + " inconsistent candidates")
            diff = compare(ref, result)
            diff.update(candidates=len(candidates), not_shared=sum(r["status"] == "NOT_SHARED" for r in candidates))
            if mode != "native":
                require(ref == result, label + " integration rank mismatch")
            summary["integration"][label] = diff
    (out / "comparison.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    for section in ("vst", "integration"):
        for label, record in summary[section].items():
            if record["positions_changed"]:
                print(f"WARNING {label} has {record['positions_changed']} changed positions, "
                      f"{record['shared']}/{record['selected']} features in common. Review comparison.json.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--rscript", type=Path, help="Also require exact ranks and numeric values with R LOESS")
    parser.add_argument("--out", type=Path, required=True)
    verify(parser.parse_args())
