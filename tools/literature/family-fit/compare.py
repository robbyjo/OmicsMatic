#!/usr/bin/env python3
"""Audit the P173 Java calculations on synthetic families against pinned R releases."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

SOURCES = {
    "kinship2_1.9.6.tar.gz": "0150bd5974c2a19885f6ff2e99f3c1f6361054a0910dcfc9dd26a8e0cd73bbf6",
    "coxme_2.2-18.1.tar.gz": "aef691d74ee75095c43d7b6ab27e01641382cfb349a8eefad972c745ac0531f5",
}
MODULES = {"kinship2": ["pedigree", "kindepth", "kinship"],
           "coxme": ["bdsmatrix", "expand.nested", "formula", "coxmeMlist", "lmekin.control", "lmekin"]}
TRAITS = ["bmi", "body_fat", "whr", "Glucose", "HDL_cholesterol", "Total_cholesterol"]
# The original BFGS stopping point and a one-dimensional Brent refit are separate checks.
LIMITS = {
    "BFGS": dict(estimate=5e-4, se=5e-5, variance=5e-4, loglik=1e-5, residual=2e-3, z=2e-3, random=2e-3),
    "Brent": dict(estimate=1e-6, se=1e-6, variance=2e-6, loglik=1e-8, residual=2e-6, z=2e-6, random=2e-6)
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def extract(archives, directory):
    for name, expected in SOURCES.items():
        file = archives / name
        check(sha(file) == expected, "Unexpected CRAN archive " + name)
        pkg = name.split("_")[0]
        (directory / pkg / "R").mkdir(parents=True)
        with tarfile.open(file, "r:gz") as archive:
            for part in ["DESCRIPTION"] + ["R/" + m + ".R" for m in MODULES[pkg]]:
                member = archive.getmember(pkg + "/" + part)
                check(member.isfile(), "Expected a regular CRAN source file")
                (directory / pkg / part).write_bytes(archive.extractfile(member).read())


def execute(args, work, label):
    env = dict(os.environ, LC_ALL="C", LANG="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               TEMP=str(work), TMP=str(work), TMPDIR=str(work))
    with (work / (label + ".log")).open("xb") as log:
        result = subprocess.run(args, cwd=work, stdout=log, stderr=subprocess.STDOUT,
                                stdin=subprocess.DEVNULL, env=env, timeout=600)
    check(result.returncode == 0, f"{label} failed. Review {label}.log and the required libraries")


def table(path, *keys):
    result = {}
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = rows.fieldnames or []
        check(len(fields) == len(set(fields)) and set(keys) <= set(fields), "Invalid header " + path.name)
        for row in rows:
            check(None not in row and None not in row.values(), "Invalid row " + path.name)
            key = tuple(row[k] for k in keys)
            check(key not in result, f"Duplicate {key} in {path.name}")
            result[key] = row
    return result


def verify_pedigree(ref, dest):
    control = table(ref / "kinship.tsv", "FID", "IID1", "IID2")
    observed = table(dest / "kinship.tsv", "FID", "IID1", "IID2")
    check(len(observed) == 1200 and len(control) == 2088, "Unexpected pedigree size")
    for (fid, a, b), row in observed.items():
        for key in {(fid, a, b), (fid, b, a)}:
            expected = control.pop(key)
            check(float(expected["K"]) == float(row["kinship"]) and
                  float(expected["A"]) == float(row["relationship"]), "Kinship mismatch")
    check(not control, "Missing pedigree pairs")


def verify_mode(ref, dest, mode, records, fits):
    verify_pedigree(ref, dest)
    summary = table(dest / "summary.tsv", "trait")
    beta = table(dest / "coefficients.tsv", "trait", "term")
    obs = table(dest / "residuals.tsv", "trait", "FID", "IID", "sample")
    screen = table(dest / "screening.tsv", "trait", "FID", "IID", "sample")
    pheno = table(ref / "phenotypes.tsv", "FID", "IID", "sample")
    check(set(summary) == {(t,) for t in TRAITS} and len(obs) == 1542, "Incomplete fit")
    check(set(screen) == {(t, *k) for t in TRAITS for k in pheno}, "Missing screening rows")
    check({k for k, r in screen.items() if r["reason"] == "INCLUDED"} == set(obs), "Screening mismatch")
    terms = {"intercept": "intercept", "age": "age", "sex2": "sex"}
    if mode == "REML":
        terms["age_sq"] = "age2"
    check(set(beta) == {(t, k) for t in TRAITS for k in terms}, "Unexpected coefficient terms")
    for t in TRAITS:
        lines = (dest / (t + "_res.phen")).read_text(encoding="utf-8").splitlines()
        check(lines[0] == "FID IID " + t, "Invalid phenotype header")
        ordered = [(k[-1], obs[t, *k]) for k in pheno if (t, *k) in obs]
        for (sample, row), line in zip(ordered, lines[1:], strict=True):
            a, b, z = line.split()
            check(a == b == sample and float(z) == float(row["z"]), "Phenotype sample or value differs")

    result = {}
    for optimizer, limits in LIMITS.items():
        maxima = {k: 0.0 for k in limits}

        def compare(field, x, y):
            error = abs(float(x) - float(y))
            check(error <= limits[field], f"{mode}/{optimizer} {field} discrepancy {error}")
            maxima[field] = max(maxima[field], error)

        for (trait,), row in summary.items():
            fit = fits.pop((optimizer, mode, trait))
            check(row["status"] == "OK" and row["n"] == fit["n"] and row["method"].upper() == mode and
                  row["scale"] == "relationship", "Model metadata mismatch")
            for term, name in terms.items():
                b = beta[trait, term]
                compare("estimate", b["estimate"], fit[name])
                compare("se", b["se"], fit[name + "_se"])
            for name in ("sigma2", "var_family"):
                compare("variance", row[name], fit[name])
            compare("loglik", row["loglik"], fit["loglik"])
        for key, row in obs.items():
            expected = records.pop((optimizer, mode, *key))
            for name in ("residual", "z", "random"):
                compare(name, row[name], expected[name])
            y = float(pheno[key[1:]][key[0]])
            if key[0] == "bmi":
                y = math.log(y)
            check(abs(y - float(row["observed"])) < 1e-10 and
                  abs(y - sum(float(row[f]) for f in ("fixed", "random", "residual"))) < 1e-10,
                  "Response or fitted decomposition differs")
        result[optimizer] = maxima
    return dict(max_abs_difference=result, estimates=len(beta), residuals=len(obs),
                retained={t: int(summary[t,]["n"]) for t in TRAITS},
                output_sha256={p.name: sha(p) for p in sorted(dest.iterdir()) if p.suffix in (".tsv", ".phen")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for arg in ("jar", "archives", "work"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    java, r = shutil.which(args.java), shutil.which(args.rscript)
    if not java or not r or not all((args.archives / f).is_file() for f in SOURCES):
        sys.exit("SKIP3. Supply Java, Rscript and both pinned CRAN archives. See family-fit.md.")
    work = args.work.resolve()
    jar = args.jar.resolve(strict=True)
    script = Path(__file__).resolve().with_name("reference.R")
    work.mkdir(mode=0o700)
    extract(args.archives, work / "src")
    ref = work / "reference"
    execute([r, "--vanilla", script, ref, work / "src"], work, "upstream")
    records = table(ref / "residuals.tsv", "optimizer", "mode", "trait", "FID", "IID", "sample")
    fits = table(ref / "fits.tsv", "optimizer", "mode", "trait")
    reports = {}
    for mode, profile in (("ML", "source"), ("REML", "methods")):
        dest = work / mode
        execute([java, "-XX:-UsePerfData", "-Djava.io.tmpdir=" + str(work), "-jar", jar, "family-fit",
                 "--pedigree", ref / "pedigree.tsv", "--phenotypes", ref / "phenotypes.tsv",
                 "--exclude", ref / "exclude.tsv", "--method", mode.lower(), "--profile", profile,
                 "--out", dest], work, mode)
        reports[mode] = verify_mode(ref, dest, mode, records, fits)
    check(not records and not fits, "Unmatched reference results")
    print(json.dumps(dict(status="PASS", archives=SOURCES, reference_sha256=sha(script),
                          synthetic_families=48, pedigree_members=312, ordered_kinship_pairs=2088,
                          phenotyped=264, native_fits=12, r_fits=24, limits=LIMITS, reports=reports,
                          controls={p.name: sha(p) for p in sorted(ref.glob("*.tsv"))}),
                     allow_nan=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, OSError, csv.Error, tarfile.TarError, subprocess.SubprocessError) as exc:
        sys.exit(f"FAIL2. {exc}. Check the archives and logs, then retry with a new work directory.")
