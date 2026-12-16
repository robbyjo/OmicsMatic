#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Evaluate GenoPred's pinned R expressions on synthetic component scores."""
import argparse
import collections
import os
import statistics
import csv
import hashlib
import json
import math
import pathlib
import random
import subprocess
import urllib.request

REV = "278467b944dc9a119d574c8b730cb76e8775627f"
SOURCES = {
    "Scripts/Ancestry_identifier/Ancestry_identifier.R":
        "9ca6816dada4c368ffdae33b07b8784bc4e884c638b8edf4a4dfd98749a13804",
    "functions/pgs.R":
        "37bf9f73c02fbc211f8a1b9bfc0dcc013212cb6369320fb15adba4efcb478e9b",
}
SEED = 7121
GROUPS = ["A", "B", "C", "D", "E"]
PCS = ["PC" + str(i) for i in range(1, 7)]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def acquire(directory, cache):
    for name, expected in SOURCES.items():
        url = f"https://raw.githubusercontent.com/opain/GenoPred/{REV}/{name}"
        if cache:
            raw = (cache / pathlib.Path(name).name).read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=60) as stream:
                raw = stream.read()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError("Unexpected source content for " + name)
        (directory / pathlib.Path(name).name).write_bytes(raw)


def generate(directory):
    rng = random.Random(SEED)
    for kind, n in (("reference", 54), ("target", 31)):
        with (directory / (kind + ".tsv")).open("w", newline="") as stream:
            out = csv.writer(stream, delimiter="\t", lineterminator="\n")
            extra = ["POP"] if kind == "reference" else ["SEX_MISMATCH", "EXCESS_HET", "MISSING"]
            out.writerow(["FID", "IID", *PCS, *extra])
            for i, group in enumerate(GROUPS):
                for j in range(n):
                    row = [round((2.75 if k == i else 0) + rng.gauss(0, 1.0), 6) for k in range(6)]
                    if kind == "target" and i == 0 and j == 0:
                        row[0] = 40
                    flags = [int(j == 4), int(j == 5), 0.0201 if j == 6 else 0.02]
                    out.writerow([f"F{i}", f"{kind}{j:03d}", *row, *([group] if kind == "reference" else flags)])


# Evaluate the hash-checked helper definitions, training, prediction and keep logic
# without invoking the genotype, plotting or pipeline setup steps.
CHECK = r"""
library(data.table)
library(caret)
library(glmnet)
setDTthreads(1)
getblock <- function(file, a, b) {
    lines <- readLines(file, warn=FALSE)
    eval(parse(text = lines[a:b]), envir = .GlobalEnv)
}
helpers <- readLines("pgs.R", warn=FALSE)
for (key in c("score_mean_sd", "score_scale")) {
    begin <- grep(paste0("^", key, "<-function"), helpers)
    end <- which(helpers == "}" & seq_along(helpers) > begin)[1]
    getblock("pgs.R", begin, end)
}
opt <- list(model_method="glmnet", output="check", out_dir=".", prob_thresh=0.95)
ref <- fread("reference.tsv")
ref_pcs <- ref[, !"POP"]
pop_data <- ref[, .(FID, IID, POP)]
targ_pcs <- fread("target.tsv")[, 1:8]
dir.create("keep_files")
script <- "Ancestry_identifier.R"
set.seed(7121)
getblock(script, 207, 207)
getblock(script, 219, 223)
getblock(script, 233, 233)
getblock(script, 272, 298)
fwrite(targ_pcs_scaled, "check.pcs", sep="\t")
fwrite(ref_pcs_centre_scale, "check.scale", sep="\t")
fwrite(model$bestTune, "check.fit", sep="\t")
print(N_group)
print(model$bestTune)
print(sapply(c("caret", "glmnet", "data.table"), function(x) as.character(packageVersion(x))))
"""


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def compare(root):
    fitted, mcs = root / "trained", root / "mcs"
    oracle_pcs = table(root / "check.pcs")
    projected = table(fitted / "scaled.tsv")
    key = lambda x: (x["FID"], x["IID"])
    check(len(projected) == len(oracle_pcs) == 155, "Target record count")
    for x, y in zip(projected, oracle_pcs):
        check(key(x) == key(y) and all(float(x[c]) == float(y[c]) for c in PCS), "Scaled PC mismatch")
    for x, y in zip(table(fitted / "scale.tsv"), table(root / "check.scale"), strict=True):
        check(x["Param"] == y["Param"] and all(math.isclose(float(x[c]), float(y[c]), abs_tol=1e-12)
              for c in ("Mean", "SD")), "Reference scale mismatch")
    selected = table(fitted / "fit.tsv")[0]
    tune = table(root / "check.fit")[0]
    check(all(math.isclose(float(tune[c]), float(selected[c]), abs_tol=1e-12)
              for c in ("alpha", "lambda")), "Cross-validated model mismatch")
    oracle = {key(row): row for row in table(root / "check.model_pred")}
    expected_keep = set()
    for group in GROUPS:
        path = root / "keep_files" / "model_based" / (group + ".keep")
        for line in path.read_text().splitlines():
            expected_keep.add((*line.split(), group))
    probs = table(fitted / "probabilities.tsv")
    check(len({(*key(row), row["POP"]) for row in probs}) == len(probs) == 775, "Incomplete probabilities")
    for row in probs:
        check(float(row["prob"]) == float(oracle[key(row)][row["POP"]]), "Probability mismatch")
        check((row["assigned"] == "true") == ((*key(row), row["POP"]) in expected_keep), "Assignment mismatch")
    observed_keep = table(fitted / "keep.tsv")
    check(len(observed_keep) == len(expected_keep)
          and {(*key(x), x["POP"]) for x in observed_keep} == expected_keep, "Keep file mismatch")

    # Separate study-specific comparison, calculated independently of Java.
    flags = {}
    for x in table(root / "target.tsv"):
        reasons = [c for c in ("SEX_MISMATCH", "EXCESS_HET") if int(x[c])]
        if float(x["MISSING"]) > 0.02:
            reasons.append("MISSING")
        flags[key(x)] = ",".join(reasons)
    group_pc1 = {}
    for x in oracle_pcs:
        p = oracle[key(x)]
        if not flags[key(x)] and float(p["A"]) == max(float(p[c]) for c in GROUPS):
            group_pc1[key(x)] = float(x["PC1"])
    mu, sd = statistics.mean(group_pc1.values()), statistics.stdev(group_pc1.values())
    counts = collections.Counter()
    rows = table(mcs / "mcs.tsv")
    check([key(x) for x in rows] == list(flags), "MCS record order")
    for x in rows:
        reason = flags[key(x)] or "OTHER_GROUP"
        if key(x) in group_pc1:
            z = (group_pc1[key(x)] - mu) / sd
            check(math.isclose(float(x["PC1_z"]), z, abs_tol=1e-12), "PC1 z mismatch")
            reason = "PASS" if abs(z) < 4 else "PC1_OUTLIER"
        else:
            check(x["PC1_z"] == "NA", "Unexpected PC1 z")
        check(x["reason"] == reason and x["include"] == str(reason == "PASS").lower(), "MCS QC mismatch")
        counts[reason] += 1
    check(counts["PC1_OUTLIER"] > 0 and counts["PASS"] > 0, "Outlier test not exercised")
    return {"source_commit": REV, "upstream_sha256": SOURCES, "seed": SEED,
            "reference_rows": 270, "target_rows": len(projected), "pc_values_matching": 930,
            "probabilities_matching": len(probs), "keep_rows_matching": len(expected_keep),
            "mcs_checks": dict(counts), "fit": selected,
            "synthetic_input_sha256": {name: digest(root / name) for name in ["reference.tsv", "target.tsv"]}}


def execute(root, command, rscript, env, cache):
    root.mkdir(parents=True, exist_ok=False)
    acquire(root, cache)
    generate(root)
    (root / "check.R").write_text(CHECK)
    subprocess.run([rscript, "--vanilla", "check.R"], cwd=root, env=env, check=True)
    standard = [*command, "project", "--reference", "reference.tsv", "--target", "target.tsv"]
    fit = ["--rscript", rscript, "--seed", str(SEED)]
    coef = ["--coefficients", "trained/coefficients.tsv"]
    subprocess.run([*standard, *fit, "--out", "trained"], cwd=root, env=env, check=True)
    subprocess.run([*standard, *coef, "--mcs-group", "A", "--out", "mcs"], cwd=root, env=env, check=True)
    for name, code, options in [
        ("missing", 3, ["--rscript", str(root / "absent-rscript"), "--seed", "1"]),
        ("bad", 2, [*coef, "--threshold", "1.2"])
    ]:
        run = subprocess.run([*standard, *options, "--out", name], cwd=root, env=env, capture_output=True)
        token = "SKIP3" if code == 3 else "FAIL2"
        check(run.returncode == code and token.encode() in run.stderr, "Unexpected " + name + " status")
        check(token in (root / name / "WARNINGS.md").read_text(), "Missing warning")
        check(not (root / name / "keep.tsv").exists(), "Failure published assignments")
    return dict(compare(root), unavailable_R=3, invalid_threshold=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("jar", "work", "receipt"):
        parser.add_argument("--" + opt, required=True, type=pathlib.Path)
    parser.add_argument("--java", default="java", help="Java executable name or absolute path")
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable name or absolute path")
    parser.add_argument("--rlib", type=pathlib.Path, help="Optional R_LIBS_USER for the subprocesses")
    parser.add_argument("--source-cache", type=pathlib.Path, help="Directory containing the two original R files")
    parser.add_argument("--public", type=pathlib.Path, help="Optional pre-feature public release JAR")
    args = parser.parse_args()
    env = dict(os.environ, LANG="C", LC_ALL="C")
    if args.rlib:
        env["R_LIBS_USER"] = str(args.rlib.resolve())
    cmd = [args.java, "-jar", str(args.jar.resolve()), "genopred", "--no-config", "--no-log"]
    result = execute(args.work.resolve(), cmd, args.rscript, env, args.source_cache)
    result["jar_sha256"] = digest(args.jar)
    if args.public:
        original = subprocess.run([args.java, "-jar", str(args.public.resolve()), *cmd[3:], "--help"],
                                  env=env, cwd=args.work, capture_output=True)
        check(original.returncode == 2 and b"unknown option: genopred" in original.stderr,
              "Expected a release predating genopred")
        result["public_jar_sha256"] = digest(args.public)
        result["public_help_exit"] = original.returncode
    result["verifier_sha256"] = digest(pathlib.Path(__file__))
    with args.receipt.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
