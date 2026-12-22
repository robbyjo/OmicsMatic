# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java selection paths with the R 1.24 and Gaussian controls from reference.R."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def compare(actual, expected, family):
    if len(actual) != len(expected) or not actual:
        raise ValueError("Unexpected row count")
    errors = {}
    tolerance = 2e-6 if family == "firth" else 1e-9
    for row, control in zip(actual, expected):
        if list(row) != list(control) or None in row:
            raise ValueError("Unexpected columns")
        for key, value in control.items():
            got = row[key]
            if key in {"step", "rank", "term", "removed", "decision"} or value == "NA":
                if got != (value.lower() if key == "removed" else value):
                    raise ValueError(f"{key} differs, {got} vs {value}")
                continue
            x, y = float(got), float(value)
            if not (math.isfinite(x) and math.isfinite(y)) or abs(x - y) > tolerance:
                raise ValueError(f"{row['term']} {key} differs, {x} vs {y}")
            errors[key] = max(abs(x-y), errors.get(key, 0))
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--controls", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    report = {"jar_sha256": sha(args.jar), "reference_sha256": sha(Path(__file__).with_name("reference.R")),
              "verifier_sha256": sha(Path(__file__)), "cases": {}}
    for case in ["firth_esoph"] + [f"{f}_{n}" for f in ("firth", "linear") for n in range(4)]:
        family = case.split("_")[0]
        folder = args.out / case
        design = args.controls / f"{case}-input.tsv"
        subprocess.run([args.java, "-jar", args.jar, "logistf", "select", "--input", design,
                        "--fixed", "G,A,B,C", "--interactions", "GA,GB,GC", "--family", family,
                        "--out", folder, "--no-config", "--no-log"], check=True)
        result = {"input_sha256": sha(design), "observations": len(table(design)), "tables": {}}
        for label in ("backward", "selection", "coefficients"):
            source = args.controls / f"{case}-{label}.tsv"
            target = folder / f"{label}.tsv"
            data = table(target)
            delta = compare(data, table(source), family)
            result["tables"][label] = {"rows": len(data), "max_absolute_error": delta,
                                       "control_sha256": sha(source), "output_sha256": sha(target)}
            if label == "selection":
                result["order"] = [r["term"] for r in data]
                result["decisions"] = [r["decision"] for r in data]
                count = 0 if case == "firth_esoph" else int(case[-1])
                if result["decisions"] != (["selected"]*count + ["stop", "not_tested", "not_tested"])[:3]:
                    raise ValueError(f"Unexpected selection in {case}")
        report["cases"][case] = result
    with (args.out / "comparison.json").open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
