# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare all selected SNPs, full and leave-block-out estimates and paired ratios."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def compare(src, dest, expected):
    def same(label, value, goal):
        nonlocal comparisons
        actual = float(value)
        check(math.isfinite(actual) and math.isfinite(goal), "Non-finite " + label)
        error = abs(actual - goal)
        limit = 2e-9 * abs(goal) + (2e-20 if label == "covariance" else 2e-14)
        check(error <= limit, f"{label} expected {goal} got {actual}")
        errors[label] = max(errors.get(label, 0), error)
        comparisons += 1

    traits = expected["options"]["targets"].split(",")
    blocks = int(expected["options"]["blocks"])
    repeats = int(expected["options"]["repeats"])
    errors = {}
    comparisons = 0
    matches = 0
    snps = list(read(src / "reference.tsv"))
    rows = read(dest / "matches.tsv")
    for trait, (members, draws) in zip(traits, expected["sampled"], strict=True):
        check(len(draws) == repeats, "Control repeat count")
        for r, draw in enumerate(draws, 1):
            check(len(set(draw)) == len(draw), "Duplicate sampled control")
            for a, b in zip(members, draw, strict=True):
                row = next(rows, None)
                check(row and row["annotation"] == trait and int(row["repeat"]) == r
                      and row["target"] == snps[a]["SNP"] and row["control"] == snps[b]["SNP"],
                      f"Sample selection differs for {trait}, repeat {r}, SNP {a}")
                for label, member in (("target", a), ("control", b)):
                    for field, name, axis in (("MAF", "maf", "maf"), ("TSS_DISTANCE", "distance", "distance")):
                        value = float(snps[member][field])
                        cutoffs = map(float, expected["options"][axis + "-cuts"].split(","))
                        check(int(row[axis + "_bin"]) == sum(value >= v for v in cutoffs)
                              and float(row[label + "_" + name]) == value, "Bin or reported value changed")
                matches += 1
    check(next(rows, None) is None, "Extra matches")
    keys = {(t, r) for t in traits for r in range(repeats+1)}
    remaining = keys.copy()
    for row in read(dest / "fits.tsv"):
        trait, r = row["annotation"], int(row["repeat"])
        remaining.remove((trait, r))
        fit = expected["fits"][trait][r]
        for key, value in fit.items():
            if key != "delete":
                same(key, row[key], value)
    check(not remaining, "Missing models")
    left = {(t, r, b) for t, r in keys for b in range(1, blocks+1)}
    for row in read(dest / "deletes.tsv"):
        trait, r, b = row["annotation"], int(row["repeat"]), int(row["block"])
        left.remove((trait, r, b))
        check(int(row["start_row"]) == expected["separators"][b-1]+1
              and int(row["end_row"]) == expected["separators"][b], "Wrong jackknife partition")
        same("delete", row["per_snp"], expected["fits"][trait][r]["delete"][b-1])
    check(not left, "Missing block estimates")
    for trait, row in zip(traits, read(dest / "results.tsv"), strict=True):
        check(row["annotation"] == trait and int(row["blocks"]) == blocks
              and int(row["repeats"]) == repeats, "Wrong summary")
        for field, value in expected["results"][trait].items():
            if field == "weak_denominator":
                check(row[field] == str(value).lower(), "Denominator warning differs")
            else:
                same(field, row[field], value)
    return dict(models=expected["models"], draws=matches, fit_rows=len(keys), deletes=len(keys)*blocks,
                numeric_comparisons=comparisons, max_abs_errors=errors,
                tables={p.name: sha(p) for p in sorted(dest.glob("*.tsv"))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "controls", "out"):
        parser.add_argument("--" + name, type=lambda x: Path(x).resolve(), required=True)
    args = parser.parse_args()
    info = json.loads((args.controls / "reference.json").read_bytes())
    ref = Path(__file__).with_name("reference.py")
    check(sha(ref) == info["reference_sha256"], "Reference script changed")
    check(set(info["cases"]) == {"joint", "single"}, "Expected both control modes")
    args.out.mkdir()
    cases = {}
    jar = sha(args.jar)
    for name, meta in info["cases"].items():
        folder = args.controls / name
        check(sha(folder / "expected.json") == meta["expected"], "Control output changed")
        expected = json.loads((folder / "expected.json").read_bytes())
        dest = args.out / name
        command = [args.java, "-jar", args.jar, "ldsc-tools", "matched"]
        for key in ("reference", "statistics", "ld"):
            filename = key + ".tsv"
            check(sha(folder / filename) == meta["inputs"][filename], "Control input changed")
            command += ["--"+key, folder / filename]
        for option, value in expected["options"].items():
            command += ["--"+option, value]
        run = subprocess.run(command + ["--out", dest], cwd=args.out, capture_output=True, timeout=300)
        check(run.returncode == 0, run.stderr.decode(errors="replace")[-1200:])
        cases[name] = compare(folder, dest, expected)
    check(sha(args.jar) == jar, "JAR changed during verification")
    report = dict(jar_sha256=jar, verifier_sha256=sha(Path(__file__)), reference_sha256=sha(ref),
                  controls_sha256=sha(args.controls / "reference.json"), cases=cases)
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print("Verified", sum(v["models"] for v in cases.values()), "models and",
          sum(v["deletes"] for v in cases.values()), "per-annotation block deletions.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        sys.exit(f"SKIP. Restore {exc.filename} or regenerate the fixtures.")
    except (KeyError, OSError, ValueError, subprocess.TimeoutExpired) as exc:
        sys.exit(f"FAILED. {exc}. Check the named inputs and retry in a new directory.")
