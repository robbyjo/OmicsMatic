# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare blocked limma-tools fits with limma 3.68.5 and statmod 1.5.3."""
import argparse
import csv
import json
import math
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

CASES = ("unbalanced", "weighted", "trim25", "fixed_negative", "fixed_positive",
         "paired_voom", "paired_treat", "paired_grade", "singletons", "subjects", "measured")
BOUND = 1e-6
BLOCK = "mode samples blocks max_size correlation trim estimated excluded".split()


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def table(path, header):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        names = next(reader, None)
        check(names == header, (path, "expected header", header, "got", names))
        rows = list(reader)
    check(rows, (path, "empty table"))
    for i, row in enumerate(rows, 2):
        check(len(row) == len(header), (path, i, "wrong width", row))
    return rows


def run(cmd, cwd):
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=240)
    if proc.returncode:
        raise ValueError((cmd, proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:]))


def compare(summary, path, expected, header, keys, *, status=False):
    actual = table(path, header + (["status"] if status else []))
    check(len(expected) == len(actual), (path, "expected rows", len(expected), "got", len(actual)))
    summary["rows"][path.stem] = len(actual)
    for i, (ref, got) in enumerate(zip(expected, actual), 2):
        check(ref[:keys] == got[:keys], (path, i, "expected IDs", ref[:keys], "got", got[:keys]))
        if status:
            check(got[-1] in ("SINGLETON", "IN_DESIGN", "UNDEFINED", "OK", "MOMENTS",
                              "DAMPING_LIMIT", "ITERATION_LIMIT", "OK_CLIPPED", "MOMENTS_CLIPPED",
                              "ITERATION_LIMIT_CLIPPED", "DAMPING_LIMIT_CLIPPED"), (path, i, got[-1]))
            counts = summary.setdefault("estimation_status", {})
            counts[got[-1]] = counts.get(got[-1], 0) + 1
        for j in range(keys, len(header)):
            field = header[j]
            left, right = ref[j], got[j]
            detail = (path, i, ref[:keys], field, "expected", left, "got", right)
            summary["values"] += 1
            if left in ("NA", "Inf", "-Inf"):
                check(left == right, detail)
                continue
            try:
                x, y = float(left), float(right)
            except ValueError as exc:
                raise ValueError(detail) from exc
            check(math.isfinite(x) and math.isfinite(y), detail)
            error = abs(x - y)
            scaled = error / max(1., abs(x))
            check(scaled <= BOUND, (*detail, "scaled error", scaled))
            summary["max_scaled_error"] = max(summary["max_scaled_error"], scaled)
            if field == "correlation":
                summary["max_abs_correlation_error"] = max(summary["max_abs_correlation_error"], error)
            if field == "p_bh":
                check((x <= .05) == (y <= .05), (*detail, "BH decision changed"))
                summary[path.stem + "_selected"] += int(y <= .05)


def fit(command, out, case, voom=None):
    ref = out / "inputs" / case
    dest = out / (case if voom is None else case + "_from_counts")
    (settings,) = table(ref / "settings.tsv", "trend lfc mode trim rho source".split())
    trend, lfc, mode, trim, rho, source = settings
    estimated = mode == "estimated"
    check(mode == ("fixed" if case.startswith("fixed_") else "estimated"), (case, settings))
    check((lfc != "NA") == (case in ("paired_treat", "paired_grade")), (case, settings))
    args = [*command, "limma-tools", "fit"]
    for name in ("expression", "design", "block", "weights", "contrasts"):
        file = ref / (name + ".tsv")
        if voom and name in ("weights", "expression"):
            file = voom / ("weights.tsv" if name == "weights" else "logcpm.tsv")
        if name not in ("weights", "contrasts") or file.is_file():
            args.extend(["--" + name, file])
    args.extend(["--trend", trend.lower()])
    if lfc != "NA":
        args.extend(["--test", "treat", "--lfc", lfc])
    if estimated:
        args.extend(["--correlation", "estimate", "--trim", trim])
    else:
        args.extend(["--correlation", rho])
    run([*args, "--out", dest], out)
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    check(status["exit_code"] == 0, (case, status))

    summary = dict(source=source, mode=mode, correlation=float(rho), rows={}, values=0,
                   max_abs_correlation_error=0., max_scaled_error=0.,
                   results_selected=0, joint_selected=0)
    for name, columns, keys in (
            ("variance", "feature mean df_residual variance df_prior prior posterior df_total", 1),
            ("results", "feature test estimate unscaled_se moderated_se t p p_bh B effect_prior", 2),
            ("joint", "feature df1 df2 F p p_bh", 1)):
        file = name + ".tsv"
        if name == "joint" and lfc != "NA":
            check(not (dest / file).exists(), (case, "unexpected joint test"))
            continue
        header = columns.split()
        compare(summary, dest / file, table(ref / file, header), header, keys)

    counts = Counter(label for _, label in table(ref / "block.tsv", ["sample", "block"]))
    corr = dest / "correlations.tsv"
    included = excluded = 0
    if estimated:
        rows = table(ref / "correlation.tsv", ["feature", "rho", "atanh"])
        check(len(rows) == summary["rows"]["variance"], (case, "wrong number of correlations"))
        excluded = sum(row[1] == "NA" for row in rows)
        included = 0 if case in ("singletons", "subjects") else len(rows) - excluded
        compare(summary, corr, rows, ["feature", "correlation", "atanh"], 1, status=True)
    else:
        check(not corr.exists(), (case, "unexpected per-feature correlations"))
    block = [mode, str(sum(counts.values())), str(len(counts)), str(max(counts.values())),
             rho, trim if estimated else "NA", str(included), str(excluded)]
    compare(summary, dest / "block.tsv", [block], BLOCK, 4)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", required=True)
    parser.add_argument("--rscript", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--classes", type=Path)
    args = parser.parse_args()
    out = args.out.resolve()
    jar = args.jar.resolve(strict=True)
    java, rscript = (str(Path(p).resolve()) if Path(p).is_file() else p
                     for p in (args.java, args.rscript))
    if args.classes:
        cp = os.pathsep.join((str(args.classes.resolve(strict=True)), str(jar)))
        command = [java, "-cp", cp, "org.jlinalg.cli.JLinAlgCli"]
    else:
        command = [java, "-jar", jar]
    out.mkdir(parents=True, exist_ok=False)
    inputs = out / "inputs"
    run([rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R"), inputs], out)
    cases = sorted(p.name for p in inputs.iterdir() if p.is_dir())
    check(cases == sorted(CASES), ("unexpected R cases", cases, "expected", sorted(CASES)))
    results = {case: fit(command, out, case) for case in CASES}
    # Also check the raw-count path, without substituting reference expression or weights.
    ref, voom = inputs / "paired_voom", out / "voom"
    run([*command, "limma-tools", "voom", "--counts", ref / "counts.tsv",
         "--design", ref / "design.tsv", "--out", voom], out)
    for name in ("paired_voom", "paired_treat", "paired_grade"):
        results[name + "_from_counts"] = fit(command, out, name, voom)
    report = dict(status="verified", tolerance=BOUND, cases=results)
    (out / "checks.json").write_bytes((json.dumps(report, sort_keys=True, allow_nan=False,
                                                  separators=(",", ":")) + "\n").encode("utf-8"))
    print(f"Verified {len(results)} blocked limma cases, {sum(s['values'] for s in results.values())} values")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
        print(f"ERROR: blocked limma verification failed: {exc}", file=sys.stderr)
        sys.exit(1)
