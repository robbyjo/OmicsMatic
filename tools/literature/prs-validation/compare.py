#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify prs-validation compare against paired base R calculations on TPMI Tables S9–S14."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError

import tpmi


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def run(*cmd):
    return subprocess.run(cmd, env=dict(os.environ, LC_ALL="C", LANG="C"),
                          stdout=subprocess.PIPE, text=True, check=True).stdout.strip()


def reproduce(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    info = tpmi.prepare(out)
    jar_hash = sha(args.jar)
    scripts = Path(__file__).resolve().parent
    ref = scripts / "compare.R"
    results = {}
    for name, models, counts in (("single", info["models"][:-1], (8310, 45, 90)),
                                 ("mix", ["LDpred2", "PRSmix+"], (404, 16, 8))):
        src, dest = out / (name + ".tsv"), out / name
        run(args.java, "-jar", args.jar, "prs-validation", "compare",
            "--input", src, "--models", ",".join(models), "--out", dest, "--no-config", "--no-log")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        check(status["exit_code"] == 0 and (dest / "WARNINGS.md").is_file(), "Check analysis status")
        version = run(args.rscript, "--vanilla", ref, src, dest)
        check(version.startswith("R version "), "Missing R verification")
        files = [dest / f for f in ("ranks.tsv", "models.tsv", "pairs.tsv")]
        ranks, stats, pairs = map(rows, files)
        check(tuple(map(len, (ranks, stats, pairs))) == counts, f"Unexpected {name} output lengths")
        results[name] = dict(r_version=version, ranks=len(ranks), models=len(stats), pairs=len(pairs),
                             input_sha256=sha(src), outputs={f.name: sha(f) for f in files})
        if name == "single":
            for panel, metric, expected in (("binary", "auc", [139, 29, 47, 33, 17]),
                                            ("quantitative", "r2", [10, 1, 13, 0, 0])):
                first = {r["model"]: int(r["first"]) for r in stats
                         if r["panel"] == panel and r["metric"] == metric}
                check([first[m] for m in models] == expected, f"Check {panel} leaders")
                results[name][panel] = first
            continue

        contrast = {(r["panel"], r["metric"]): r for r in pairs}
        pooled = contrast["All", "r2"]
        check((pooled["n"], pooled["wins"], contrast["All", "auc"]["wins"]) == ("57", "54", "40"),
              "Check PRSmix+ paired counts")
        check(math.isclose(float(pooled["p"]), 1.0650470214e-13, rel_tol=1e-9)
              and math.isclose(float(pooled["mean_delta"]), 0.01119095759613945, rel_tol=1e-10),
              "Check paired R2 comparison")
        declines = sorted(r["trait"] for r in ranks if r["panel"] == "All" and r["metric"] == "r2"
                          and r["model"] == "PRSmix+" and r["rank"] == "2.0")
        check(declines == ["594", "696.42", "790.6"], "Check PRSmix+ declines")
        for group, fold in zip(info["groups"], (1.770139622, 1.351046232, 1.349598028)):
            check(math.isclose(float(contrast[group, "r2"]["mean_ratio"]), fold, rel_tol=1e-9),
                  f"Check {group} mean of R2 ratios")
        results[name].update(contrasts=pairs, r2_declines=declines)
    info["warnings"].append("Group3 mean R2 ratio 1.349598 rounds to 1.350. The paper prints 1.349.")
    check(sha(args.jar) == jar_hash, "JAR changed during validation")
    report = dict(jar_sha256=jar_hash, verifier_sha256=sha(Path(__file__)),
                  source_sha256=sha(Path(tpmi.__file__)), reference_sha256=sha(ref),
                  helper_sha256=sha(scripts.parent / "emmax_study_tables.py"),
                  study=info, checks=results)
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for warning in info["warnings"]:
        print("WARNING", warning, file=sys.stderr)
    print("Verified 8,714 ranks, 61 model summaries and 98 paired comparisons against", version)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    try:
        reproduce(args)
    except (FileNotFoundError, URLError, TimeoutError) as exc:
        print("SKIP3", exc, "Check Java, JAR, Rscript and access to the workbook. Retry in a new directory.",
              file=sys.stderr)
        return 3
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as exc:
        print("FAIL2", exc, "Review the source, versions and logs. Use a new output directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
