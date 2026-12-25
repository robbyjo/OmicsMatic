#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both the P155 profiles and explicit numeric designs with R nlme."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

from study import COMMIT, PINS, digest

KEYS = {"fit": ("method",), "fixed": ("term",), "coefficients": ("term",),
        "covariance": ("row", "column"), "random": ("row", "column"), "variance": ("term",),
        "subjects": ("subject", "term"), "observations": ("index",), "contrasts": ("contrast", "term"),
        "lrt": ("full", "reduced")}
EQUAL = {"method", "subject", "term", "row", "column", "index", "df", "n", "subjects",
         "weight", "time", "contrast", "reduced", "full"}
MODELS = {"Fig2f": "intercept", "Fig2f_null": "intercept", "Fig3g": "both", "Fig4a": "slope"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path, keys):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = rows.fieldnames
        data = {}
        for row in rows:
            key = tuple(row[k] for k in keys)
            require(key not in data and None not in row and None not in row.values(),
                    f"Repeated or incomplete record {path} {key}")
            data[key] = row
        require(data, f"Empty table {path}")
        return fields, data


def compare(expected, actual, table, explicit):
    keys = KEYS[table]
    a, left = read(expected, keys)
    b, right = read(actual, keys)
    require(a == b and left.keys() == right.keys(), f"Schema or keys differ for {actual}")
    differences = {}
    for index, row in left.items():
        for field, ref in row.items():
            tested = right[index][field]
            message = f"{actual} {index} {field} expected {ref}, got {tested}"
            if field == "model":
                require(tested == ("design" if explicit else ref), message)
            elif field in EQUAL:
                require(tested == ref or (field == "time" and float(ref) == float(tested)), message)
            else:
                x, y = float(ref), float(tested)
                require(math.isfinite(x) and math.isfinite(y), message)
                if field in {"logLik", "AIC", "BIC"} or table == "lrt":
                    require(abs(x - y) <= 1e-8, message)
                elif field == "p_value":
                    require(math.isclose(x, y, abs_tol=0, rel_tol=5e-5), message)
                elif field == "response":
                    require(abs(x - y) <= 1e-12, message)
                else:
                    require(math.isclose(x, y, abs_tol=2e-6, rel_tol=3e-6), message)
                differences[field] = max(differences.get(field, 0), abs(x - y))
    return dict(rows=len(left), max_abs=differences, sha256=digest(actual))


def validate(folder):
    meta = json.loads((folder / "metadata.json").read_text("utf-8"))
    require(meta["status"] == "PASS" and meta["fits"] == 8 and meta["commit"] == COMMIT
            and meta["input_sha256"] == PINS, "Unexpected study source or fit inventory")
    tools = Path(__file__).resolve().parent
    require(meta["reference_sha256"] == digest(tools / "reference.R") and
            meta["study_sha256"] == digest(tools / "study.py"), "Source versions differ")
    require({path.relative_to(folder).as_posix(): digest(path) for path in folder.rglob("*.tsv")}
            == meta["table_sha256"], "Reference tables changed")
    for key, checksum in PINS.items():
        require(digest(folder / key) == checksum, f"Changed author file {key}")
    return meta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("jar", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    ref, jar, out = [p.resolve() for p in (args.reference, args.jar, args.out)]
    if not shutil.which(args.java) or not jar.is_file() or not (ref / "metadata.json").is_file():
        sys.exit("SKIP3. Supply --java, the built JAR and verified study.py outputs. See docs/literature/longitudinal.md.")
    meta = validate(ref)
    out.mkdir()
    runs = {}
    for model, random in MODELS.items():
        for method in ("ML", "REML"):
            oracle = ref / model / method
            for explicit in (True, False):
                if not explicit and model == "Fig2f_null":
                    continue
                name = f"{model}-{method}-" + ("design" if explicit else "profile")
                dest = out / name
                params = (["--random", random, "--input", ref / model / "design.tsv"] if explicit else
                          ["--profile", model.lower(), "--input", ref / (model + ".tsv")])
                command = [args.java, "-jar", jar, "nlme", *params, "--method", method.lower(),
                           "--out", dest, "--no-config"]
                subprocess.run(command, cwd=out, check=True)
                result = {}
                for table in KEYS:
                    expected = oracle / f"{table}.tsv"
                    if table == "contrasts" and (explicit or model not in ("Fig3g", "Fig4a")):
                        continue
                    if table == "lrt":
                        if explicit or model != "Fig2f":
                            continue
                        expected = ref / "lrt.tsv"
                    result[table] = compare(expected, dest / f"{table}.tsv", table, explicit)
                runs[name] = result
    require(len(runs) == 14 and validate(ref) == meta, "Missing checks or changed references")
    record = dict(status="PASS", reference_sha256=digest(ref / "metadata.json"), independent_fits=8,
                  java_invocations=len(runs), runs=runs, study="P155", bootstrap_reproduced=False,
                  lag_search_reproduced=False)
    with (out / "summary.json").open("x", encoding="utf-8") as target:
        json.dump(record, target, indent=2, allow_nan=False)
        target.write("\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, csv.Error, subprocess.CalledProcessError) as error:
        sys.exit(f"FAIL2. {error}. Inspect the input tables and logs and run again in a new folder.")
