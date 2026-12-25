#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged estimator to controls produced by reference.R. Standard library only."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(source, actual, metrics):
    expected, got = rows(source), rows(actual)
    require(len(expected) == len(got) > 0, f"Unexpected row count in {actual}")
    for i, (a, b) in enumerate(zip(expected, got), 1):
        for k, value in a.items():
            label = f"{source.parent.name}/{source.name} row {i} {k}"
            require(k in b, f"{label} missing")
            if k in ("decision", "method", "term") or value == "NA":
                require(value == b[k], f"{label} expected {value}, found {b[k]}")
                metrics["unavailable" if value == "NA" else "labels"] += 1
            else:
                x, y = float(value), float(b[k])
                require(math.isfinite(y) and math.isclose(x, y, rel_tol=2e-10, abs_tol=2e-12),
                        f"{label} R {x}, Java {y}")
                metrics["numeric"] += 1
                key = source.stem + "_max_error"
                metrics[key] = max(metrics.get(key, 0), abs(x-y))


def check(opts):
    controls, out = opts.controls.resolve(), opts.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    command = [opts.java, "-jar", str(opts.jar.resolve()), "mendelian-randomization",
               "egger-simex", "--no-config"]

    def run(input_file, dest, options, status=0):
        p = subprocess.run(command + ["--input", str(input_file), "--out", str(dest)] + options,
                           cwd=out, capture_output=True, timeout=180)
        message = (p.stdout + p.stderr).decode("utf8", errors="replace")
        require(p.returncode == status, f"{dest.name} unexpected exit {p.returncode}. {message}")
        info = json.loads((dest / "analysis-status.json").read_text("utf8"))
        require(info["exit_code"] == status, "Mismatch in exit status")
        if status:
            reason = "SKIP3" if status == 3 else "FAIL2"
            require(reason in message and reason in (dest / "WARNINGS.md").read_text("utf8"), reason)
            require(not list(dest.glob("*.tsv")), "Unexpected analysis output on failure")
        return message

    profiles = ("ldl", "unequal", "mixed", "linear", "variance", "unstable",
                "threshold1", "threshold2", "threshold3", "threshold4", "weighted", "floor")
    results = {}
    for name in profiles:
        folder = controls / name
        s, = rows(folder / "settings.tsv")
        args = ["--seed", s["seed"], "--simulations", s["B"], "--lambda", s["lambda"],
                "--fit", s["fit"], "--variance-fit", s["variance"], "--policy", s["policy"],
                "--i2", s["metric"], "--alpha", s["alpha"]]
        dest = out / name
        message = run(folder / "input.tsv", dest, args)
        diag, = rows(dest / "diagnostics.tsv")
        require(diag["diagnostic"] == s["metric"].upper(), "Wrong diagnostic")
        report = {"decision": diag["decision"], "n": int(diag["n"]), "numeric": 0,
                  "labels": 0, "unavailable": 0, "options": s}
        for table in ("diagnostics.tsv", "path.tsv", "results.tsv"):
            if table == "diagnostics.tsv" or diag["decision"] != "SUPPRESS":
                compare(folder / table, dest / table, report)
            else:
                require(not (dest / table).exists(), "Suppressed output was emitted")
                require("SUPPRESS" in message, "Missing suppression warning")
        if name == "unstable":
            require(report["unavailable"] == 10 and "Negative extrapolated variance" in message,
                    "Missing variance warning or invalid inference")
        if name == "ldl":
            report["public_control"] = dict(diagnostics=diag, path=rows(dest / "path.tsv"),
                                            results=rows(dest / "results.tsv"))
        results[name] = report

    example = controls / "unequal" / "input.tsv"
    run(out / "missing.tsv", out / "missing", [], 3)
    run(example, out / "degenerate", ["--lambda", ".5,.5"], 2)
    run(example, out / "needs-choice", ["--policy", "p125"], 2)
    run(example, out / "nonfinite", ["--lambda", "0.3,Inf"], 2)
    with (out / "checks.json").open("x", encoding="utf8") as stream:
        json.dump(dict(controls=results, negative_checks={"missing": 3, "degenerate": 2,
                  "needs-choice": 2, "nonfinite": 2}), stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"Matched {len(results)} controls and {sum(r['numeric'] for r in results.values())} numeric fields")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("jar", "controls", "out"):
        parser.add_argument("--" + option, required=True, type=Path)
    check(parser.parse_args())
