#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the Java P155 models against freshly generated study.py reference tables."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

from study import COMMIT, PINS, digest, skip


def require(test, message):
    if not test:
        raise ValueError(message)


def table(root, name, n):
    with (root / (name + ".tsv")).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(len(rows) == n, f"{name} has {len(rows)} rows, expected {n}")
    return rows


def keyed(rows, *fields):
    result = {tuple(float(row[k]) if k == "time" else row[k] for k in fields): row for row in rows}
    require(len(result) == len(rows), f"Duplicate key on {fields}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    java = shutil.which(args.java)
    jar, ref, out = (p.resolve() for p in (args.jar, args.reference, args.out))
    if not java or not jar.is_file():
        skip("SKIP3. Supply a working --java and --jar with gamlss and r-survival.")
    if not (ref / "metadata.json").is_file():
        skip("SKIP3. Run study.py successfully first and supply its folder with --reference.")
    meta = json.loads((ref / "metadata.json").read_text(encoding="utf-8"))
    here = Path(__file__).resolve().parent
    require(meta["status"] == "PASS" and meta["commit"] == COMMIT and meta["input_sha256"] == PINS
            and meta["study_sha256"] == digest(here / "study.py")
            and meta["reference_sha256"] == digest(here / "reference.R"), "Unexpected reference provenance")
    tables = {p.name: digest(p) for p in ref.glob("*.tsv")}
    require(len(tables) == 10 and tables == meta["table_sha256"]
            and all(digest(ref / f) == h for f, h in PINS.items()), "Reference data changed")
    out.mkdir(parents=True)
    jar_hash = digest(jar)

    def run(name, command, figure, options):
        dest = out / name
        cmd = [str(Path(java).resolve()), "-jar", str(jar), command, name, "--input",
               str(ref / (figure + ".tsv")), "--group", "group", *options.split(), "--out", str(dest)]
        proc = subprocess.run(cmd, cwd=out)
        if proc.returncode == 3:
            skip(f"SKIP3. Resolve missing data for {name} and repeat in a new directory.")
        require(proc.returncode == 0, f"Check the {name} diagnostics")
        return dest

    groups = ["Cas9", "Cas9 + FOXA1", "HNF4G-KO", "HNF4G-KO + FOXA1"]
    fits = keyed(table(ref, "fits", 12), "model", "reference")
    coef = keyed(table(ref, "estimates", 76), "model", "reference", "parameter", "index")
    pred = keyed(table(ref, "fitted", 480), "model", "reference", "index")
    results = {}
    maxima = {}

    def same(label, expected, actual, atol=0.0, rtol=0.0):
        a, b = float(expected), float(actual)
        delta = abs(a - b)
        require(math.isfinite(a) and math.isfinite(b) and delta <= atol + rtol * abs(a),
                f"{label} differs, expected {a} and got {b}")
        maxima[label] = max(maxima.get(label, 0.0), delta)

    for model in ("nbi", "poisson", "logno-rc"):
        time = model == "logno-rc"
        boundary = model == "nbi"
        figure = "Fig4c" if time else "Fig4b"
        data = table(ref, figure, 40)
        opt = "--response time --event event --sigma-group true" if time else "--response count --log-predictors days"
        dest = run(model, "gamlss", figure, opt + " --id id --refit-all true")
        actual = keyed(table(dest, "fit", 4), "reference")
        nterms = 8 if time else 6 if boundary else 5
        coefs = keyed(table(dest, "refits", nterms * 4), "reference", "parameter", "index")
        obs = keyed(table(dest, "refitted-observations", 160), "reference", "index")
        require(table(dest, "coefficients", nterms) == list(coefs.values())[:nterms]
                and table(dest, "observations", 40) == list(obs.values())[:40], "Primary output mismatch")
        maxima = {}
        for group in groups:
            a, b = fits[model, group], actual[group,]
            require(a["converged"] == "TRUE" and b["converged"] == "true" and b["model"] == model
                    and b["poisson_boundary"] == str(boundary).lower()
                    and b["covariance"] == ("qr" if boundary else "hessian"), f"Unexpected {model} fit status")
            for col in ("n", "df", "iterations"):
                same(col, a[col], b[col])
            for col in ("deviance", "aic", "bic"):
                same(col, a[col], b[col], 2e-7)
            terms = ["(Intercept)"] + ["group:" + level for level in groups if level != group]
            for parameter, names in (("mu", terms if time else terms + ["log(days)"]),
                                     ("sigma", terms if time else terms[:1] if boundary else [])):
                for i, name in enumerate(names, 1):
                    a, b = coef[model, group, parameter, str(i)], coefs[group, parameter, str(i)]
                    require(b["term"] == name, f"Misaligned {group} coefficient {name}")
                    if boundary and parameter == "sigma":
                        require(all(b[c] == "NA" for c in ("std_error", "statistic", "p_value", "df")),
                                "Do not use dispersion tests at the Poisson boundary")
                        continue
                    same("test_df", 32 if time else 35, b["df"])
                    same("estimate", a["estimate"], b["estimate"], 2e-7)
                    same("std_error", a["std_error"], b["std_error"], 5e-7)
                    same("statistic", a["statistic"], b["statistic"], 1e-5)
                    same("p_value", a["p_value"], b["p_value"], 0, 1e-5)
            for i, row in enumerate(data, 1):
                a, b = pred[model, group, str(i)], obs[group, str(i)]
                require(row["id"] == b["id"] and row["group"] == b["group"]
                        and row.get("event", "NA") == b["event"], f"Unexpected row {i}")
                same("response", row["time" if time else "count"], b["response"])
                same("mu", a["mu"], b["mu"], 2e-7)
                if time:
                    same("sigma", a["sigma"], b["sigma"], 2e-7)
                elif boundary:
                    require(0 < float(a["sigma"]) < 1e-4 and 0 < float(b["sigma"]) < 1e-4,
                            "Expected the NBI Poisson limit")
                else:
                    require(a["sigma"] == b["sigma"] == "NA", "Unexpected Poisson scale")
        results[model] = dict(fits=4, tested_coefficients=4 * (nterms - int(boundary)),
                              suppressed_dispersion_tests=4 if boundary else 0, predictions=160,
                              primary=actual[groups[0],], max_abs_error=maxima)

    maxima = {}
    options = "--time time --event event"
    km = run("km", "r-survival", "Fig4c", options)
    curve = keyed(table(km, "curve", 32), "stratum", "time")
    for key, r in keyed(table(ref, "km", 32), "stratum", "time").items():
        for col in ("n_risk", "n_event", "n_censor", "survival"):
            same(col, r[col], curve[key][col], 1e-14)
    lr = run("logrank", "r-survival", "Fig2e", options)
    test = table(lr, "test", 1)[0]
    for col, value in table(ref, "logrank", 1)[0].items():
        same(col, value, test[col], 0, 1e-12)
    require(all(r["n"] == "13" for r in table(lr, "groups", 2)), "Expected 13 mice in each group")
    require(jar_hash == digest(jar) and tables == {p.name: digest(p) for p in ref.glob("*.tsv")},
            "Inputs changed during the comparison")
    report = dict(status="PASS", paper="P155", models=results, km_rows=32, logrank=test,
                  survival_max_abs_error=maxima, reference_sha256=digest(ref / "metadata.json"))
    with (out / "summary.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS. Read WARNINGS.md in the reference directory. Four boundary dispersion tests were excluded.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, csv.Error, subprocess.SubprocessError) as error:
        print(f"FAIL2. {error}. Check the study inputs, runtime and package. Use a new output folder.", file=sys.stderr)
        sys.exit(2)
