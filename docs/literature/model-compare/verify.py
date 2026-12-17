"""Verify model-compare against R and public aggregate tables, without individual study data."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import openpyxl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p244

pmcprefix="https://pmc-oa-opendata.s3.amazonaws.com/"
checks={'P120.xlsx':('PMC12695664.1/41588_2025_2410_MOESM4_ESM.xlsx','4a7f5045747e35b26b223ad3dc6de93d0453967ce109409948ee5200549e5008'),'P168.xlsx':('PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx','8bd52a3c4bedc317f154247c3d19931ad8c1e1f2bbae8f3f13ff023860e299d2')}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixtures(d):
    rng = random.Random(19)
    scores, models = [], []
    for i in range(79):
        y = rng.randint(0, 1)
        scores.append([i, y, rng.randrange(7)+y, rng.randrange(8)+2*y, rng.randrange(10)-y])
        x, a, b, c = [rng.gauss(0, 1) for _ in range(4)]
        models.append([i, 0.4*x+0.2*a+b, x+a, b+c, x+c, a, c, b+0.7*a])
    write(d/"roc.tsv", "id outcome baseline new third", scores)
    write(d/"models.tsv", "id y first second score covariate other x", models)
    write(d/"groups.tsv", "id r1 n1 r2 n2",
          [(1, .85, 48, .61, 79), (2, -.61, 54, -.12, 88), (3, .97, 4, -.12, 15),
           (4, .16, 321, .16, 113), (5, .87, 441, .1, 126)])


def compare(d, name, actual):
    ref = read(d/(name+".ref"))
    require(len(ref) == len(actual) > 0, (name, len(ref), len(actual)))
    errors = []
    for i, (a, b) in enumerate(zip(actual, ref)):
        for key, text in b.items():
            if text == "NA":
                require(a[key] == "NA", (name, i, key))
                continue
            x, y = float(a[key]), float(text)
            delta = 0 if x == y else abs(x-y)
            require(delta < 2e-10, (name, i, key, x, y))
            errors.append(delta)
    return dict(rows=len(ref), comparisons=len(errors), max_abs_error=max(errors))


def reference(d, rscript, run):
    fixtures(d)
    subprocess.run([rscript, "--vanilla", HERE/"reference.R"], check=True, cwd=d)
    result = {}
    path = run("roc", "roc", d/"roc.tsv", "--scores", "baseline,new,third")
    for name in ("auc", "curve", "paired"):
        result[name] = compare(d, name, read(path/(name+".tsv")))
    fits = read(d/"nagelkerke.ref")
    write(d/"models-fit.tsv", "model n null_deviance deviance",
          [(i, a["n"], a["null_deviance"], a["deviance"]) for i, a in enumerate(fits)])
    p = run("nagelkerke", "fits", d/"models-fit.tsv")
    result["nagelkerke"] = compare(d, "nagelkerke", read(p/"results.tsv"))
    for alt in ("two.sided", "greater", "less"):
        p = run("cocor", alt, d/"groups.tsv", "--alternative", alt.replace(".", "-"))
        result[alt] = compare(d, alt, read(p/"results.tsv"))
    for mode in ("bootstrap", "partial", "residual"):
        args = ["--covariates", "covariate,other"] if mode == "partial" else []
        p = run(mode, mode, d/"models.tsv", "--seed", "123", "--draws", "1199", *args)
        result[mode] = compare(d, mode, read(p/"results.tsv"))
    return dict(runtime=(d/"runtime.txt").read_text().splitlines(), checks=result)


def workbook(source, name, sheet, start, end):
    p = source/name
    require(digest(p) == checks[name][1], "Changed workbook "+name)
    book = openpyxl.load_workbook(p, read_only=True, data_only=True)
    try:
        return list(book[sheet].iter_rows(min_row=start, max_row=end, values_only=True))
    finally:
        book.close()


def published(d, source, run):
    # Rounded, reported AUCs have insufficient information for a paired DeLong test.
    rows = workbook(source, "P120.xlsx", "ST20", 3, 6)
    table = [(r[0], int(str(r[2]).replace(",", "")), float(r[3].split()[0]),
              "NA" if i == 0 else float(r[4].split()[0])) for i, r in enumerate(rows)]
    require(len(table) == 4 and {r[1] for r in table} == {5252}, "P120 ST20 sample sizes")
    write(d/"summary.tsv", "model n auc published_delta", table)
    p = run("reported", "P120", d/"summary.tsv", "--compare", "previous")
    audit = read(p/"results.tsv")
    require(len(audit) == 3 and all(abs(float(a["residual"])) < 1e-14 for a in audit), "P120")
    p120 = dict(auc=[r[2] for r in table], table_n=5252, article_baseline_n=5452,
                differences=[float(r["published_delta"]) for r in audit],
                note="The reason for the different sample counts is unresolved. No paired tests from summaries.")

    data, skipped, expected = [], {}, {}
    for i, r in enumerate(workbook(source, "P168.xlsx", "ST15", 5, 1119), 5):
        for j, (u, v) in enumerate([(11, 13), (11, 15), (13, 15)]):
            n, a, m, b, prob = r[u], r[u+1], r[v], r[v+1], r[17+j]
            key = f"row{i}_pair{j+1}"
            if not all(isinstance(x, (int, float)) for x in [n, a, m, b, prob]) or (
                    min(n, m) <= 3 or max(abs(a), abs(b)) >= 1):
                skipped[key] = prob
                continue
            expected[key] = prob
            data.append((key, a, n, b, m))
    write(d/"pairs.tsv", "id r1 n1 r2 n2", data)
    path = run("cocor", "P168", d/"pairs.tsv")
    actual = {a["id"]: float(a["p"]) for a in read(path/"results.tsv")}
    require(len(expected) == 3191 and len(skipped) == 154 and actual.keys() == expected.keys(), "P168 rows")
    maximum = max(abs(actual[k]-v) for k, v in expected.items())
    require(maximum < 1e-12, ("P168", maximum))
    p168 = dict(compared=len(expected), max_abs_error=maximum, excluded=len(skipped),
                excluded_reported_probabilities=skipped, reported_zeros=sum(v == 0 for v in expected.values()),
                note="Boundary or incomplete inputs omitted. Two-sided Fisher is consistent with the table.")

    mirror = source/"P244"
    study = p244.check(mirror if mirror.exists() else None)
    names = "id r1 n1 r2 n2"
    write(d/"P244.tsv", names, [[a[k] for k in names.split()] for a in study["comparisons"]])
    path = run("cocor", "P244", d/"P244.tsv", "--alternative", "greater")
    require(study["article_U"]["matches_at_printed_precision"], "P244 published U")
    for a, b in zip(read(path/"results.tsv"), study["comparisons"], strict=True):
        require(a["id"] == b["id"] and abs(float(a["p"])-b["reference_p"]) < 1e-13 and
                abs(float(a["z"])-b["reference_z"]) < 1e-11, ("P244", a))
        b.update(java_p=float(a["p"]), java_z=float(a["z"]))
    return dict(P120=p120, P168=p168, P244=study)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "jar", "out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    result = dict(jar_sha256=digest(jar), workbooks={k: [pmcprefix+v, h] for k, (v, h) in checks.items()})
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)

        def run(mode, label, source, *flags):
            target = d/("run-"+label)
            subprocess.run([args.java, "-jar", jar, "model-compare", mode, "--input", source,
                            "--out", target, *flags, "--no-config", "--no-log"], check=True, cwd=d)
            require(json.loads((target/"analysis-status.json").read_text())["exit_code"] == 0, label)
            return target

        result["R"] = reference(d, args.rscript, run)
        result.update(published(d, args.source.resolve(), run))
    require(digest(jar) == result["jar_sha256"], "JAR changed during validation")
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, allow_nan=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
