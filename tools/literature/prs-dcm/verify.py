"""Check P088 public evidence and compare generated cohorts with independent R fits."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import urllib.request

import openpyxl
import studies

HERE = Path(__file__).resolve().parent


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(f):
    with f.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def evidence(pins, refs, root):
    for name, record in pins["sources"].items():
        path = (refs or root) / name
        if not refs:
            with urllib.request.urlopen(record["url"], timeout=120) as src, path.open("xb") as dest:
                shutil.copyfileobj(src, dest)
        check(sha(path) == record["sha256"], ("Verify original bytes", name))
    return studies.audit(refs or root)


def crosscheck(directory, pins):
    # Use the stated block headings to test correspondence. Preserve conflicting row labels.
    book = openpyxl.load_workbook(directory / "P088.xlsx", read_only=True, data_only=True)
    records = {r["score"]: r for r in pins["performance"]}
    comparison = []
    try:
        for number, block, row in [(31, "PGS004946", 5), (31, "PGS004947", 9),
                                   (32, "PGS004950", 20), (32, "PGS004951", 6)]:
            sheet = book[book.sheetnames[number-1]]
            record = records[block]
            check(sheet.cell(row, 1).value == "European ancestry", (number, row))
            check((sheet.cell(row, 3).value, sheet.cell(row, 4).value) == (record["n"], record["cases"]),
                  (number, row, "Counts"))
            original = sheet.cell(row, 9).value
            same = round(original, 2) == round(record["odds"], 2)
            check(same == (number == 31), "Reassess publication vs catalog odds")
            comparison.append(dict(table=number, row=row, score_from_heading=block, performance=record["id"],
                                   n=record["n"], published_or=original, catalog_or=record["odds"],
                                   matches_at_two_decimals=same))
    finally:
        book.close()
    return comparison


def write(path, records):
    with path.open("x", newline="", encoding="ascii") as dst:
        csv.writer(dst, delimiter="\t", lineterminator="\n").writerows(records)


def simulate(folder):
    rng = random.Random(20261221)
    fields = ["FID","IID","ancestry","sex","age","outcome","carrier"] + ["PC"+str(i) for i in range(1,11)]
    for group, ids in [("aou", ["PGS004946","PGS004947"]), ("aumc", ["PGS004950","PGS004951"])]:
        people = []
        for i in range(1280):
            anc = ["EUR","AFR","AMR","OTHER"][i % 4]
            sex = rng.choice(["M","F"])
            age = rng.randint(21,84)
            pcs = [rng.gauss(0,1) for _ in range(10)]
            x, z = rng.gauss(0,1), rng.gauss(0,1)
            a = 0.12*x + 0.09*pcs[2] - 0.02*pcs[0] + 0.04
            b = 0.2*z + 0.19*pcs[0] + 0.14*x
            carrier = int(rng.random() < 0.36)
            eta = -1.1 + 0.43*x + 0.24*z + 0.62*carrier + 0.009*(age-40) - 0.1*pcs[1]
            y = int(rng.random() < 1/(1+math.exp(-eta)))
            people.append(["F"+str(i//80), "I"+str(i%80), anc, sex, age, y if i%23 else "NA",
                           carrier if i%13 else "NA", *pcs, a, b])
        write(folder/(group+".tsv"), [fields+ids, *people])
        if group == "aou":
            write(folder/"cohort.tsv", [fields] + [r[:-2] for r in people])
            for name, key, j in [("gwas","SCORE1_SUM",-2), ("mtag","BETA_SUM",-1)]:
                rng.shuffle(people)
                write(folder/(name+".tsv"), [["FID","IID",key]] + [[*r[:2], r[j]] for r in people])


def run(cmd, folder):
    r = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=600)
    check(r.returncode == 0, (str(cmd[0]), (r.stdout+r.stderr)[-1000:]))


def data(path, keys):
    result = {}
    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = tuple(row[k] for k in keys)
            check(key not in result, ("Repeated key", key))
            result[key] = row
    return result


def compare(original, native, group, name, keys, expected):
    r = data(original/name, keys)
    j = data(native/name, keys)
    check(len(r) == expected and r.keys() == j.keys(), (name, len(r), len(j), r.keys() ^ j.keys()))
    peak, n = 0, 0
    for key, row in r.items():
        for field, value in row.items():
            if field in keys:
                continue
            test = j[key][field]
            if value == "NA":
                check(test == value, (name, key, field))
            else:
                x, y = float(value), float(test)
                delta = abs(x-y)
                check(math.isfinite(x) and math.isfinite(y) and delta < 2e-7, (name, key, field, x, y))
                peak = max(peak,delta)
                n += 1
        if name == "associations.tsv":
            primary = group == "aou" or row["group"] in ("ALL","EUR","NON_EUR","MALE","FEMALE")
            cutoff = 0.00625 if group == "aou" else 0.005
            check(j[key]["cutoff"] == (str(cutoff) if primary else "NA"), ("cutoff",key))
            check(j[key]["significant"] == (str(float(row["p"]) < cutoff).lower() if primary else "NA"),
                  ("decision",key))
    return dict(rows=expected,numeric_values=n,max_absolute_error=peak)



def exercise(args, root, inputs, name, group, sd, basis, score, adjustment):
    original = root/(name+"-R")
    original.mkdir()
    native = root/name
    run([args.rscript, "--vanilla", HERE/"compare.R", inputs/(group+".tsv"), group,
         original, sd, basis, score, adjustment], root)
    source = inputs/("cohort.tsv" if name == "within" else group+".tsv")
    cmd = [args.java, "-jar", args.jar.resolve(), "prs-validation", "dcm", "--cohort", group,
           "--input", source, "--standardize", sd, "--out", native]
    if group == "aou":
        cmd.extend(["--tertiles", basis, "--tertile-score", score, "--carrier-adjustment", adjustment])
    if name == "within":
        cmd.extend(["--gwas", inputs/"gwas.tsv", "--mtag", inputs/"mtag.tsv"])
    run(cmd, root)
    check(len((native/"exclusions.tsv").read_text().splitlines()) == 1, ("Excluded fit", name))
    n = 8 if group == "aou" else 22
    specs = [("associations.tsv", ["model","group"], n),
             ("discrimination.tsv", ["model","group","prediction"], 2*n)]
    if group == "aou":
        specs.append(("carrier.tsv", ["model","group","reference","carrier","tertile"], 24))
    else:
        specs.append(("case-only.tsv", ["model","group"], 2))
    results = {file: compare(original, native, group, file, keys, count) for file, keys, count in specs}
    return results, hashes(native)


def hashes(folder):
    return {p.name: sha(p) for p in sorted(folder.glob("*.tsv"))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs", type=Path, help="Directory containing pinned P088.xml and P088.xlsx")
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--examples", type=Path, help="New directory for generated synthetic inputs")
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    args = p.parse_args()
    pins = json.loads((HERE/"references.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp).resolve()
        inputs = root/"inputs"
        inputs.mkdir()
        simulate(inputs)
        report = dict(jar_sha256=sha(args.jar), synthetic=True, study=evidence(pins, args.refs, root),
                      crosscheck=crosscheck(args.refs or root, pins), inputs=hashes(inputs),
                      cases={}, products={})
        for spec in [("pooled","aou","sample","pooled","mtag","covariates"),
                     ("within","aou","population","within","gwas","none"),
                     ("amsterdam","aumc","sample","","","")]:
            case, files = exercise(args, root, inputs, *spec)
            report["cases"][spec[0]] = case
            report["products"][spec[0]] = files
        result = json.dumps(report, indent=2, allow_nan=False)
        if args.examples:
            shutil.copytree(inputs, args.examples)
        with args.out.open("x", encoding="utf-8") as f:
            f.write(result+"\n")


if __name__ == "__main__":
    main()
