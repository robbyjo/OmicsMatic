# SPDX-License-Identifier: GPL-3.0-or-later
"""Check packaged logistf against direct R fits and independent grouped likelihoods."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from logistf_study import prepare
from logistf_study_check import compare
from logistf_study_workbooks import table, workbook_results


class Unavailable(Exception):
    """A dependency needed to run the comparison is unavailable."""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def run(*args, log=None):
    completed = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               encoding="utf-8", errors="replace", timeout=300)
    if log:
        log.write_text(completed.stdout, encoding="utf-8")
    if completed.returncode:
        message = f"{args[0]} exited {completed.returncode}. {completed.stdout[-1500:]}"
        if completed.returncode == 3 and args[0] == "java":
            raise Unavailable(message)
        raise ValueError(message)
    return completed.stdout


def number(text):
    value = float(text)
    require(math.isfinite(value), f"Nonfinite value {text}")
    return value


def direct_rows(path, terms):
    with path.open(encoding="utf-8") as file:
        records = list(csv.DictReader(file, delimiter="\t"))
    require([r["term"] for r in records] == terms, f"Unexpected term order in {path}")
    return [{k: v if k == "term" else number(v) for k, v in r.items()} for r in records]


def audit_p211(path):
    digest = "a20284c41eeeb6b36a06ab8f843af69ee5188e862bfc8f262002f43f1a1cef4a"
    require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, "Unexpected P211 workbook digest")
    s1, s3, s6 = (table(path, sheet) for sheet in ("Table_S1", "Table_S3", "Table_S6"))
    require(len(s1[3:]) == 117, "P211 Bonferroni denominator changed")
    models = {r[f"A{i}"]: r[f"B{i}"] for i, r in enumerate(s3[3:], 4)}
    columns = {"M": "DEFGH", "U": "IJKLM", "DEL": "NOPQR", "DUP": "STUVW"}
    wins = dict.fromkeys(columns, 0)
    selected = {}
    unmatched = []
    for i, row in enumerate(s1[3:], 4):
        if row[f"C{i}"] != "binary":
            continue
        trait = row[f"A{i}"]
        p_values = {}
        for model, letters in columns.items():
            beta, se, lower, upper, p = (number(row[f"{c}{i}"]) for c in letters)
            require(lower <= beta <= upper and se > 0 and 0 <= p <= 1,
                    f"P211 invalid estimate for {trait}, model {model}")
            p_values[model] = p
        winner = min(p_values, key=p_values.get)
        require(list(p_values.values()).count(p_values[winner]) == 1, f"P211 model tie for {trait}")
        if trait in models:
            require(models[trait] == winner, f"P211 disagrees with the Table S3 dosage model for {trait}")
        else:
            unmatched.append(trait)
        wins[winner] += 1
        selected[trait] = p_values[winner]
    s3_only = sorted(set(models) - {r[f"A{i}"] for i, r in enumerate(s1[3:], 4)})
    require(sorted(unmatched) == ["bilirubin_disease", "mineral"]
            and s3_only == ["bilirubin_disorder", "mineral_disorder"], "P211 trait labels changed")
    primary = {t for t, p in selected.items() if p <= .05 / 117}
    strict = {t for t, p in selected.items() if p <= .05 / (4 * 117)}
    require((len(selected), len(primary), len(strict)) == (60, 16, 14),
            "P211 binary-trait totals changed")
    require(primary == {r[f"A{i}"] for i, r in enumerate(s6[4:], 5)}, "P211 Table S6 roster changed")
    return {"binary_traits": len(selected), "tested_models": sum(wins.values()) * len(columns),
            "model_agreements_by_exact_trait_match": len(selected) - len(unmatched),
            "unmatched_S1": sorted(unmatched), "unmatched_S3": s3_only,
            "winning_models": wins, "primary": len(primary), "strict": len(strict),
            "primary_only": sorted(primary - strict)}


def audit(sources):
    tables = workbook_results(sources)
    checks = {"P211_S1": audit_p211(sources / "P211.xlsx")}
    for sheet, expected in (("ST13", (1776, 0, 33)), ("ST14", (824, 24, 30))):
        columns = tables["R033"][sheet]["clusters"].values()
        counts = {key: sum(c[key] for c in columns)
                  for key in ("reported_pairs", "unreported_p_values", "below_published_cutoff")}
        require(len(columns) == 8 and tuple(counts.values()) == expected, f"R033 {sheet} totals changed")
        checks["R033_" + sheet] = counts
    by = tables["R039"]
    require(len(by["coefficients"]) == 6 and by["maximum_by_difference"] < 4e-7,
            "R039 ST17 Benjamini-Yekutieli adjustment disagrees")
    checks["R039_ST17"] = {"coefficients": 6, "maximum_by_difference": by["maximum_by_difference"]}
    return checks


def direct_fit(folder, design):
    name = design["name"]
    directory = folder / "direct" / name
    terms = design["predictors"]
    run("Rscript", "--vanilla", TOOLS / "logistf_study.R",
        folder / "designs" / (name + ".tsv"), directory, log=folder / (name + ".log"))
    beta = direct_rows(directory / "coefficients.tsv", ["(Intercept)", *terms])
    tests = direct_rows(directory / "tests.tsv", terms)
    differences = [abs(r["stock"] - r["independent"]) for r in beta]
    differences.extend(abs(r["stock_se"] - r["augmented_se"]) for r in beta)
    differences.extend(abs(r["stock_" + k] - r["independent_" + k]) for r in tests
                       for k in ("full", "null", "lr", "p", "lower", "upper"))
    require(max(differences) <= 1e-5, f"Grouped independent estimates disagree for {name}")
    return {"coefficients": beta, "tests": tests}, max(differences)


def packaged_fit(jar, folder, design, term, engine):
    name, cols = design["name"], design["predictors"]
    directory = folder / ("linux-original" if engine == "original" else "native") / (name + "-" + term)
    directory.parent.mkdir(exist_ok=True)
    command = ["fit-original", "--expected-version", "1.26.1"] if engine == "original" else ["fit"]
    run("java", "-jar", jar, "logistf", *command, "--input", folder / "designs" / (name + ".tsv"),
        "--response", "outcome", "--predictors", ",".join(cols), "--test", term, "--null", "0",
        "--confidence", "0.95", "--out", directory, "--no-config", "--no-log",
        log=directory.with_suffix(".log"))
    require(not (directory / "WARNINGS.md").exists(), f"Review warnings under {directory}")
    direct_rows(directory / "coefficients.tsv", ["(Intercept)", *cols])
    return directory.parent


def verify(jar, sources, folder):
    if sys.version_info < (3, 11):
        raise Unavailable("Use Python 3.11 or newer for this comparison.")
    if not jar.is_file():
        raise Unavailable(f"Supply the packaged OmicsMatic JAR with --jar, missing {jar}.")
    if not shutil.which("java") or not shutil.which("Rscript"):
        raise Unavailable("Put Java 21 and Rscript on PATH before running the comparison.")
    if not __debug__:
        raise ValueError("Run Python without optimization so that source checks remain enabled.")
    check = ('if (!requireNamespace("logistf",quietly=TRUE) || '
             'as.character(packageVersion("logistf"))!="1.26.1" || '
             '!requireNamespace("jsonlite",quietly=TRUE)) quit(status=3)')
    if subprocess.run(["Rscript", "--vanilla", "-e", check], timeout=60).returncode:
        raise Unavailable("Make logistf 1.26.1 and jsonlite available to Rscript --vanilla.")
    for name in ("PMC3472993.1.xml", "PMC3866940.1.xml", "R033.xlsx", "R039.xlsx", "P211.xlsx"):
        if not (sources / name).is_file():
            raise Unavailable(f"Save {name} in --sources using the link in LOGISTF.md.")
    workbook = audit(sources)
    folder.mkdir(parents=True, exist_ok=False)
    roster = prepare(sources, folder / "designs")
    fitted = {}
    grouped_max = 0.0
    for design in roster:
        fitted[design["name"]], error = direct_fit(folder, design)
        grouped_max = max(grouped_max, error)
    comparisons = {}
    for engine in ("native", "original"):
        for design in roster:
            for term in design["predictors"]:
                runs = packaged_fit(jar, folder, design, term, engine)
        metrics = compare({"fitted": fitted}, runs, engine)
        require(metrics["tested_contrasts"] == 7, f"Incomplete {engine} contrasts")
        comparisons[engine] = metrics["maximum_absolute_errors"]
    original = json.loads(run("Rscript", "--vanilla", TOOLS / "logistf/verify_fto_original.R", folder))
    control = folder / "esoph"
    control.mkdir()
    run("Rscript", "--vanilla", TOOLS / "logistf/verify_original.R", control, jar)
    esoph = json.loads((control / "measurement.json").read_text(encoding="utf-8"))
    require(len(esoph) == 3, "Incomplete offset, tail or intercept checks")
    with jar.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    summary = {"jar_sha256": digest, "logistf": "1.26.1", "workbooks": workbook,
               "fto_input_sha256": {d["name"]: d["input_sha256"] for d in roster},
               "grouped_max_abs_difference": grouped_max, "fto_max_abs_difference": comparisons,
               "original_fto_fields": original, "esoph": esoph}
    (folder / "comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n",
                                              encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        verify(args.jar.resolve(), args.sources.resolve(), args.out.resolve())
    except Unavailable as exc:
        print(f"SKIP3. {exc} Restore the prerequisite and retry with a new --out.", file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2. {type(exc).__name__} {exc}. Check inputs and logs, then retry with a new --out.",
              file=sys.stderr)
        return 2
    print(f"PASS. See {args.out / 'comparison.json'} for the measured differences.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
