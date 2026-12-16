#!/usr/bin/env python3
"""Compare both GenABEL model fits and the rank transform with recorded human data."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

TOOLS = Path(__file__).resolve().parents[1]
TWIN = "30fd956b1614e62ace5d64b79b5e0142a2bfe9cf3ce404d166d199f3e4c466ac"
FIELDS = ("residualY", "pgresidualY", "grresidualY")

# A public longitudinal example for the sequencing of operations in R036.
MEAN_HEIGHT = """
suppressPackageStartupMessages(library(GenABEL))
stopifnot(packageDescription("GenABEL")$Version == "1.8-0",
          packageDescription("GenABEL.data")$Version == "1.0.0")
x <- nlme::Oxboys
stopifnot(nrow(x)==234, all(table(x$Subject, x$Occasion)==1), all(is.finite(x$height)))
by_id <- split(x$height, x$Subject)
stopifnot(length(by_id)==26L)
d <- data.frame(id=paste0("person", seq_along(by_id)),
                height=sprintf("%.17g", vapply(by_id, mean, numeric(1))))
write.table(d, commandArgs(TRUE)[1], sep="\\t", quote=FALSE, row.names=FALSE)
cat(R.version.string, packageDescription("GenABEL")$Version,
    packageDescription("GenABEL.data")$Version, packageDescription("nlme")$Version, sep="\\t")
"""


def read(path):
    return json.loads(path.read_text())


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def call(*args, expected=0, stdin=None):
    run = subprocess.run(args, capture_output=True, text=True, input=stdin)
    if run.returncode != expected:
        raise RuntimeError(f"Expected exit {expected}, got {run.returncode} from {args[0]}. "
                           f"{run.stderr[-500:]}")
    return run.stdout


def script(name, *args):
    return call(sys.executable, "-B", TOOLS / ("genabel_" + name + ".py"), *args)


def check_diagnostic(folder, code):
    check(read(folder / "analysis-status.json")["exit_code"] == code,
          "Unexpected recorded status in " + folder.name)
    warning = (folder / "WARNINGS.md").read_text()
    check(("SKIP3" if code == 3 else "FAIL2") in warning, "Missing warning in " + folder.name)
    for name in ("fit.tsv", "polygenic.rds", "residuals.tsv", "fixed-effects.tsv",
                 "inverse.tsv", "rank-normal.tsv"):
        check(not (folder / name).exists(), "Unexpected result in " + folder.name)


def inspect_skin(study):
    model = read(study / "P219-SKIN-RESULTS.json")
    check(model["cases"] == len(model["models"]) == 40 and len(model["routes"]) == 4
          and all(v["completed"] == 40 and not v["failed"] for v in model["routes"].values()),
          "Expected all 40 cases from each of the four fit methods")
    errors = []
    reduced = []
    for row in model["models"]:
        adapter = row["comparison"]["stock_adapter"]
        check(row["fit"]["stock"]["n"] == 322 and adapter["n"] == 0
              and adapter["term_labels_identical"] and adapter["coefficient"]["max_abs"] < 1e-9
              and all(adapter[k] < 1e-9 for k in ("minimum", "h2", "total_variance",
                                                 "genetic_variance", "environmental_variance")),
              "Original fit or adapter coefficient changed")
        for field in FIELDS:
            d = adapter[field]
            check(d["finite_a"] == d["finite_b"] == d["jointly_finite"],
                  "Residual missingness changed")
            if field != "grresidualY" or row["fixed"] != "0":
                check(d["jointly_finite"] == 322, "Missing original residuals")
            if d["jointly_finite"]:
                errors.append(d["max_abs"])
        if row["design"] == "age-bmi":
            reduced.append(row["comparison"]["stock_native"]["h2"])
    check(len(reduced) == 16 and max(reduced) < 2e-5 and max(errors) < 1e-9,
          "Reduced native fit or adapter residuals changed")
    profiles = [r for r in read(study / "P219-SKIN-PROFILE.json")["rows"]
                if r["runtime"] == "native" and r["fixed"] == "free"]
    check(len(profiles) == 32, "Incomplete independent profile checks")
    delta = max(abs(r["source_minimum_minus_analytic"]) for r in profiles)
    raw = max(r["raw_residual_max_abs"] for r in profiles)
    check(delta < 1e-6 and raw < 1e-6, "Native likelihood or raw residual check failed")
    return dict(cases_per_route=model["cases"], stock_adapter_max_abs_residual=max(errors),
                reduced_max_abs_h2_difference=max(reduced), profile_checks=len(profiles),
                profile_max_abs_objective_difference=delta, profile_max_abs_raw_difference=raw,
                designs=model["designs"], boundaries=model["full_free_estimator_boundaries"])


def inspect_twins(path):
    cases = read(path)["cases"]
    check(len(cases) == 5, "Incomplete OpenMx comparisons")
    counts = {}
    for comparator in ("original", "independent"):
        values = [v for r in cases.values() for v in r["comparison"][comparator].values()]
        size = sum(v["values"] for v in values)
        check(size == 301905, "Unexpected OpenMx field count")
        counts[comparator] = dict(fields=size,
            missing_disagreements=sum(v["disagree_finite"] for v in values),
            undefined_in_both=sum(v["both_nonfinite"] for v in values),
            max_element_scaled=max(v["max_element_scaled"] for v in values))
    return counts


def validate(a):
    check(__debug__, "Run with Python assertions enabled")
    for f in (a.jar, a.rscript, a.twin_data, a.study / "P219-SKIN-COHORT.json"):
        if not f.is_file():
            raise FileNotFoundError(f)
    if not a.r_library.is_dir() or not shutil.which("java"):
        raise FileNotFoundError("Missing R library directory or Java executable")
    check(sha(a.twin_data) == TWIN, "Use the pinned twinData input")
    os.environ.update(R_LIBS_USER=str(a.r_library), LC_ALL="C", OPENBLAS_NUM_THREADS="1",
                      OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    out = a.out
    out.mkdir(parents=True, exist_ok=False)
    mean_file = out / "mean-height.tsv"
    packages = 'cat(all(vapply(c("GenABEL", "GenABEL.data", "nlme"), requireNamespace, logical(1), quietly=TRUE)))'
    if call(a.rscript, "--vanilla", "-e", packages).strip() != "TRUE":
        raise FileNotFoundError("Load GenABEL 1.8-0, GenABEL.data 1.0.0 and nlme with the selected R")
    try:
        versions = call(a.rscript, "--vanilla", "-", mean_file, stdin=MEAN_HEIGHT).strip().split("\t")
    except RuntimeError as exc:
        raise RuntimeError("Check the selected R version, GenABEL 1.8-0, GenABEL.data 1.0.0 "
                           "and nlme packages. " + str(exc)) from exc

    # Use distinct paths for direct R, native Java, adapter and block calculations.
    study = a.study
    meta = read(study / "P219-SKIN-COHORT.json")
    check(meta["individuals"] == 322 and len(meta["selected"]) == 16
          and meta["array_rows"] == 450531 and meta["finite_beta_values"] == 145070982,
          "Wrong skin cohort or feature set")
    for route in ("stock", "blocks", "adapter", "native"):
        if not (study / route / "status.json").is_file():
            raise FileNotFoundError("Run genabel_p219_models.py for " + route)
    for filename in ("P219-SKIN-RESULTS.json", "P219-SKIN-PROFILE.json"):
        check(not (study / filename).exists(), "Use a fresh comparison directory")
    digest = sha(a.jar)
    script("p219_compare", study, digest)
    script("p219_profile_check", study)
    skin = inspect_skin(study)

    twin = out / "twins"
    twin.mkdir()
    call(a.rscript, "--vanilla", TOOLS / "genabel_native_controls.R", a.twin_data, twin)
    script("native_controls", "--jar", a.jar, "--work", twin, "--source-data", a.twin_data,
           "--result", out / "native.json")
    twins = inspect_twins(out / "native.json")
    script("original_controls", "--jar", a.jar, "--work", out / "course",
           "--rscript", a.rscript, "--r-library", a.r_library, "--receipt", out / "original.json")
    original = read(out / "original.json")
    check(original["original_comparisons"] == len(original["diagnostics"]) == 6,
          "Incomplete original software checks")
    diagnostics = {}
    for name, report in original["diagnostics"].items():
        check_diagnostic(out / "course" / name, report["exit_code"])
        diagnostics[name] = report["exit_code"]

    probe = "cg01543583"
    residuals = study / "stock" / (probe + "-age-bmi-free-pedigree") / "residuals.tsv"
    residual_file = out / "selected-residuals.tsv"
    with residuals.open(newline="") as src, residual_file.open("w", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        cols = ("id", *FIELDS)
        writer.writerow(cols)
        for row in csv.DictReader(src, delimiter="\t"):
            writer.writerow([row[k] for k in cols])

    # Three-level coded control with a tied maximum. These are artificial values.
    ordinal = out / "three-level.tsv"
    ordinal.write_text("id\tcategory\n" + "".join(
        f"test{i}\t{v}\n" for i, v in enumerate([0, 1, 0, 1, 1, 2, 2, 2, "NA"])))
    script("rank_controls", "--jar", a.jar, "--rscript", a.rscript,
           "--table", f"mean_height={mean_file}", "--table", f"three_level={ordinal}",
           "--table", f"raw={study / 'inputs/raw-beta.tsv'}",
           "--table", f"residuals={residual_file}", "--output", out / "rank")
    ranks = read(out / "rank/RANK-NORMAL.json")["cases"]
    for name, n, missing in (("raw", 5152, 0), ("residuals", 966, 0),
                             ("mean_height", 26, 0), ("three_level", 8, 1), ("controls", 22, 26)):
        check((ranks[name]["finite"], ranks[name]["missing"]) == (n, missing),
              "Unexpected rank-transform coverage for " + name)
    for name, code in (("constant", 2), ("binary", 2), ("missing", 3)):
        check_diagnostic(out / "rank" / (name + "-java"), code)
        diagnostics["rank-" + name] = code
    for name, kinship, extra, code in (
            ("flat-likelihood", "unrelated.tsv", [], 3),
            ("missing-matrix", "absent.tsv", [], 3),
            ("invalid-h2", "pedigree.tsv", ["--fix-h2", "1.1"], 2)):
        dest = out / name
        call("java", "-jar", a.jar, "genabel", "polygenic", "--no-config", "--no-log",
             "--trait", probe, "--phenotypes", study / "inputs/phenotypes.tsv",
             "--kinship", study / "inputs" / kinship, *extra, "--out", dest, expected=code)
        check_diagnostic(dest, code)
        diagnostics[name] = code
    result = dict(jar_sha256=digest, versions=versions, skin=skin, twins=twins,
                  course_comparisons=original["original_comparisons"],
                  rank=ranks, diagnostics=diagnostics)
    (out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar", "study", "rscript", "r-library", "twin-data", "out"):
        parser.add_argument("--" + flag, required=True, type=lambda v: Path(v).resolve())
    args = parser.parse_args()
    try:
        validate(args)
    except FileNotFoundError as exc:
        print(f"SKIP3. {exc}. Supply the missing prerequisite and rerun in a fresh directory.",
              file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the input versions and private logs.", file=sys.stderr)
        return 2
    print(f"PASS. Review the boundary comparisons in {args.out / 'comparison.json'}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
