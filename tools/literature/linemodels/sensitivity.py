# SPDX-License-Identifier: GPL-3.0-or-later
"""Evaluate the ambiguous 34-trait count by leaving out each UKB row pair in turn."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def require(test, detail):
    if not test:
        raise ValueError(detail)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def analyze(study, jar, java, out):
    require(not out.exists(), "Use a new output directory")
    require(jar.is_file(), "Supply the executable JAR with --jar")
    source = study / "h2.tsv"
    benchmark = study / "published.tsv"
    pins = {p.name: sha(p) for p in (source, benchmark, jar)}
    h2 = table(source)
    paper = table(benchmark)
    key = lambda row: (row["REGION"], row["TRAIT"])
    keys = {key(r) for r in h2}
    require(len(h2) == len(keys) == len(paper) == 76 and keys == {key(r) for r in paper},
            "Use the full Table S9 trait set from study.py")
    names = [r["TRAIT"] for r in h2 if r["REGION"] == "X"]
    require(len(names) == 38 and set(names) == {r["TRAIT"] for r in h2 if r["REGION"] == "autosome"},
            "Check cohort IDs in both regions")
    ukb = [name for name in names if not name.startswith("FinnGen:")]
    require(len(ukb) == 35, "Expected 35 UKB trait IDs")
    models = ("F-XCI", "E-XCI", "N-XCI")
    expected = {}
    for row in paper:
        p = [float(row[m.replace("-", "_")]) for m in models]
        require(all(0 <= x <= 1 for x in p) and abs(sum(p)-1) <= .00016, "Check S9 probabilities")
        expected[key(row)] = models[p.index(max(p))] if max(p) > .8 else "uncategorized"

    out.mkdir()
    changes = []
    totals = {"X": 0, "autosome": 0}
    analyses = []
    for i, omit in enumerate(ukb, 1):
        folder = out / f"{i:02d}"
        folder.mkdir()
        path = folder / "h2.tsv"
        # Preserve input bytes and ordering. Omit only the UKB entry in both
        # regions. Keep the three FinnGen entries for scoring, never training.
        path.write_bytes(b"".join(line for line in source.read_bytes().splitlines(keepends=True)
                                  if line.split(b"\t")[0] != omit.encode("utf-8")))
        result = folder / "fit"
        process = subprocess.run([java, "-jar", jar, "linemodels", "r051", "--input", path,
                                  "--training", "ukb", "--out", result, "--no-config", "--no-log"],
                                 capture_output=True)
        if process.returncode:
            print(process.stderr.decode(errors="replace"), file=sys.stderr)
            raise ValueError(f"Fit failed for omission {omit}. Check {result} and rerun in a new directory")
        diag = table(result / "diagnostics.tsv")
        require(len(diag) == 6 and all(r["TRAINED"] == "34" and r["SCORED"] == "37" for r in diag),
                f"Unexpected sample sizes for {omit}")
        rows = table(result / "classification.tsv")
        require(len(rows) == 74 and {key(r) for r in rows} == {k for k in keys if k[1] != omit},
                f"Unexpected predictions for {omit}")
        before = len(changes)
        for row in rows:
            region, trait = key(row)
            p = float(row["PROBABILITY"])
            require(math.isfinite(p) and 0 <= p <= 1 and row["BEST"] in models, "Invalid probability or model")
            group = row["BEST"] if p > .80 else "uncategorized"
            require(group == row["GROUP"], "Incorrect strict classification threshold")
            totals[region] += 1
            if group != expected[region, trait]:
                changes.append(dict(omitted=omit, region=region, trait=trait, published=expected[region, trait],
                                    fitted=group, best=row["BEST"], probability=p))
        analyses.append(dict(omitted=omit, changed=len(changes)-before, input_sha256=sha(path),
                             calls_sha256=sha(result/"classification.tsv")))
    require(pins == {p.name: sha(p) for p in (source, benchmark, jar)}, "An input changed during analysis")
    return dict(scope="Single UKB omission sensitivity only. No particular omission is attributed to the authors.",
                sha256=pins, analyses=analyses, classifications=totals, changes=changes)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("study", "jar", "out"):
        p.add_argument("--"+arg, type=Path, required=True)
    p.add_argument("--java", default="java")
    args = p.parse_args()
    try:
        report = analyze(args.study, args.jar, args.java, args.out)
        with (args.out / "sensitivity.json").open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")
        print("Checked 35 UKB omissions against Table S9. Changed assignments:", len(report["changes"]))
        print("WARNING. These are sensitivity fits. No 34-trait list is specified in the methods.", file=sys.stderr)
    except FileNotFoundError as e:
        p.exit(3, f"SKIP3. {e}\nSupply Java and the complete study.py output directory.\n")
    except (OSError, ValueError, KeyError, csv.Error) as e:
        p.exit(2, f"FAIL2. {e}\nCheck the input and use a new directory.\n")


if __name__ == "__main__":
    main()
