#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged parallel-dist with reference.R. Pass --reference twice for a cross-release check."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys

from study import SOURCES, digest, require, skip


def rows(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def versions(path):
    return {r["package"]: r["version"] for r in rows(path / "versions.tsv")}


def difference(expected, actual):
    a, b = float(expected), float(actual)
    if math.isfinite(a):
        require(math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-11), f"R {expected}, Java {actual}")
        return abs(a-b)
    require(a == b or (math.isnan(a) and math.isnan(b)), f"Nonfinite mismatch {expected}, {actual}")
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--reference", type=Path, action="append", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1, choices=(1, 2, 3, 4))
    args = parser.parse_args()
    java = shutil.which(args.java)
    jar, study, out = args.jar.resolve(), args.study.resolve(), args.out.resolve()
    refs = [p.resolve() for p in args.reference]
    if not java or not jar.is_file():
        skip("Supply --java and --jar pointing to a working Java installation and the packaged CLI.")
    if not (study / "study.json").is_file() or not all((r / "cases.tsv").is_file() for r in refs):
        skip("Finish study.py and reference.R first, then retry with their result directories.")
    meta = json.loads((study / "study.json").read_text(encoding="utf-8"))
    require(meta["status"] == "PASS" and meta["sources"] == SOURCES
            and meta["script_sha256"] == digest(Path(__file__).with_name("study.py"))
            and meta["tables"] == {p.name: digest(p) for p in study.glob("*.tsv")}, "Study input changed")
    ref = refs[0]
    tests = rows(ref / "cases.tsv")
    require(len(tests) == len({r["name"] for r in tests}) == 141 and len({r["method"] for r in tests}) == 41,
            "Unexpected control set")
    for r in refs:
        for filename in ("positions", "continuous", "edge", "bits", "series", "cov", "precision",
                         "community", "cases", "dimensions"):
            require(digest(r / (filename + ".tsv")) == digest(ref / (filename + ".tsv")),
                    f"Differing {filename} input across R versions. Check these runs separately")
    out.mkdir(parents=True)
    original = digest(jar)

    def check(test):
        name = test["name"]
        require(re.fullmatch(r"[A-Za-z0-9.+-]+", name) and name not in (".", ".."), "Invalid case ID")
        data = test["input"]
        require(data in {"@genus","bits","positions","community","continuous","series","edge"}, "Invalid input")
        src = (study if data.startswith("@") else ref) / (data.lstrip("@") + ".tsv")
        dest = out / name
        opts = [] if test["options"] == "-" else test["options"].split()
        if "--cov" in opts:
            idx = opts.index("--cov")+1
            require(opts[idx] in ("cov.tsv","precision.tsv"), "Unknown covariance input")
            opts[idx] = str(ref / opts[idx])
        require(all(s in {"--step-pattern","--normalize","--band","--p","--cov","--inverted",
                         "--transform","--window-size"} for s in opts if s.startswith("--")), "Unknown option")
        cmd = [java, "-Dfile.encoding=UTF-8", "-jar", str(jar), "parallel-dist", "--input", str(src),
               "--method", test["method"], "--threads", "2", "--out", str(dest), *opts]
        proc = subprocess.run(cmd, cwd=out, capture_output=True, timeout=240)
        require(proc.returncode == 0, f"{name} failed. {proc.stderr.decode('utf-8','replace')[-360:]}")
        observed = rows(dest / "pairs.tsv")
        require(len(observed) == int(test["pairs"]), f"Wrong number of pairs for {name}")
        maximum = 0.0
        undefined = 0
        for ri, r in enumerate(refs):
            expected = rows(r / ("expected-" + name + ".tsv"))
            for a, b in zip(expected, observed, strict=True):
                key = (a["row"], a["column"])
                require(key == (b["row"], b["column"]), f"Pair order mismatch in {name}")
                try:
                    delta = difference(a["distance"], b["distance"])
                except ValueError as exc:
                    raise ValueError(f"{name} at {key}. {exc}") from exc
                if delta is None:
                    undefined += int(ri == 0)
                else:
                    maximum = max(maximum, delta)
        if undefined:
            require((dest / "WARNINGS.md").is_file(), f"No warning for {name}")
        return dict(method=test["method"], pairs=len(observed), nonfinite=undefined, max_absolute_error=maximum)

    results, errors = {}, []
    with ThreadPoolExecutor(args.jobs) as pool:
        tasks = {row["name"]: pool.submit(check, row) for row in tests}
        for name, task in tasks.items():
            try:
                results[name] = task.result()
            except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
                print(f"FAIL2. {name} {exc}", file=sys.stderr, flush=True)
                errors.append(name)
    require(not errors, f"Failed comparisons {errors}")
    require(digest(jar) == original, "JAR changed")
    summary = dict(status="PASS", methods=41, versions=[versions(r) for r in refs],
                   cases=results, pairs=sum(v["pairs"] for v in results.values()),
                   nonfinite=sum(v["nonfinite"] for v in results.values()),
                   dimensions=rows(ref / "dimensions.tsv"), study_sha256=digest(study / "study.json"))
    with (out / "summary.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS. Read the study scope and the nonfinite pair counts in summary.json.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, csv.Error, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check the inputs and package and repeat in a new folder.", file=sys.stderr)
        sys.exit(2)
