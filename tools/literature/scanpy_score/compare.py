# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify Java control membership, cell scores, sample medians and phase calls."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def indexed(path, *keys):
    with path.open(encoding="utf-8", newline="") as f:
        result = {}
        for row in csv.DictReader(f, delimiter="\t"):
            key = tuple(row[k] for k in keys)
            if key in result or None in row:
                raise ValueError(f"Malformed or duplicate row in {path} for {key}")
            result[key] = row
        return result


def equal_keys(expected, actual, what):
    if expected.keys() != actual.keys():
        raise ValueError(f"{what} differences: {sorted(expected.keys() ^ actual.keys())[:10]}")


def measure(expected, actual, name):
    delta = abs(expected - actual)
    if not math.isfinite(delta) or delta > 1e-12:
        raise ValueError(f"Mismatch for {name}: expected {expected}, found {actual}")
    return delta


def compare(args, case, count):
    ref = args.reference / case
    options = read(ref / "args.json")
    files = ["controls.tsv", "targets.tsv", "scores.tsv", "medians.tsv"]
    if case == "cycle":
        files.append("phases.tsv")
    outputs = []
    for fmt in ("tsv", "mtx"):
        dest = args.out / (case + "-" + fmt)
        cmd = [args.java, "-jar", args.jar, "scanpy-tools", "score-genes",
               "--matrix", ref / ("matrix." + fmt), "--cells", ref / "cells.tsv",
               "--sets", ref / "sets.tsv", "--aggregate-by", "donor", "--out", dest, *options]
        if (ref / "pool.tsv").exists():
            cmd.extend(["--pool", ref / "pool.tsv"])
        if fmt == "mtx":
            cmd.extend(["--genes", ref / "genes.tsv"])
        subprocess.run(cmd, check=True)
        if read(dest / "analysis-status.json")["exit_code"] != 0:
            raise ValueError(f"Failed {case} {fmt}")
        outputs.append(dest / "results")
    folder, sparse = outputs
    for f in files:
        if (folder / f).read_bytes() != (sparse / f).read_bytes():
            raise ValueError(f"Different dense and sparse outputs in {case} {f}")
    selected = indexed(folder / "controls.tsv", "set", "gene")
    targets = indexed(folder / "targets.tsv", "set", "gene")
    equal_keys(indexed(ref / "controls.tsv", "set", "gene"), selected, case + " controls")
    equal_keys(indexed(ref / "sets.tsv", "set", "gene"), targets, case + " targets")
    expected = indexed(ref / "expected.tsv", "set", "cell")
    actual = indexed(folder / "scores.tsv", "set", "cell")
    equal_keys(expected, actual, case + " cell scores")
    if len(expected) != count:
        raise ValueError(f"Incomplete reference for {case}")
    groups = indexed(ref / "cells.tsv", "cell")
    sample = defaultdict(list)
    max_error = 0
    for key, row in expected.items():
        name, cell = key
        ref_score = float(row["score"])
        val = actual[key]
        if int(val["n_targets"]) != sum(s == name for s, _ in targets):
            raise ValueError(f"Wrong signature size {key}")
        if int(val["n_controls"]) != sum(s == name for s, _ in selected):
            raise ValueError(f"Wrong reference size {key}")
        max_error = max(max_error, measure(ref_score, float(val["score"]), key))
        measure(ref_score, float(val["target_mean"]) - float(val["control_mean"]), key)
        sample[name, groups[(cell,)]["donor"]].append(ref_score)
    medians = indexed(folder / "medians.tsv", "set", "group")
    equal_keys(sample, medians, case + " medians")
    max_median = 0
    for key, values in sample.items():
        if int(medians[key]["n_cells"]) != len(values):
            raise ValueError(f"Incorrect cell count {key}")
        max_median = max(max_median, measure(statistics.median(values), float(medians[key]["median"]), key))
    phases = 0
    if case == "cycle":
        calls = indexed(ref / "phases.tsv", "cell")
        if len(calls) != 8 or calls != indexed(folder / "phases.tsv", "cell"):
            raise ValueError("Phase discrepancy")
        phases = len(calls)
    return dict(scores=count, controls=len(selected), phases=phases, medians=len(medians),
                max_score_error=max_error, max_median_error=max_median, args=options,
                controls_sha256=digest(ref / "controls.tsv"), dense_sparse_identical=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    meta = read(args.reference / "meta.json")
    files = {f.relative_to(args.reference).as_posix(): digest(f)
             for f in args.reference.glob("*/*") if f.is_file()}
    if files != meta["files_sha256"]:
        raise ValueError("Reference payload changed")
    cases = dict(default=16, ordered=16, cycle=16)
    version = meta["versions"]["scanpy"]
    if version in {"1.10.4", "1.13.0"}:
        cases.update(excluded=16)
    elif version != "1.9.1":
        raise ValueError("Unexpected Scanpy version")
    if version == "1.13.0":
        cases.update(generator=16, archived=60, pbmc=700)
    results = {name: compare(args, name, size) for name, size in cases.items()}
    report = dict(cases=results, scores=sum(cases.values()), versions=meta["versions"],
                  python=meta["python"], sources_sha256=meta["sources_sha256"],
                  reference_manifest_sha256=digest(args.reference / "meta.json"))
    (args.out / "comparison.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n",
                                              encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
