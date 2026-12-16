# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both prepared contrasts against the archived nebula R implementation on synthetic data."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess

if not __debug__:
    raise SystemExit("Run without -O to enable comparisons.")


def sha(file):
    with file.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def tsv(file):
    with file.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(file, records):
    with file.open("x", encoding="utf-8", newline="") as fh:
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(records)


def fixture(case):
    rng = random.Random(123)
    cells = [["barcodekey","Channel","AgeDeath","Sex","Race","PMI","RIN","Condition",
              "nCount_RNA","nFeature_RNA"]]
    counts = [["gene"]]
    counts += [["gene%02d" % i] for i in range(10)]
    for subject in range(25):
        group = case if subject % 2 else "CON"
        factors = [rng.randint(26,78), rng.choice("FM"), rng.choice("AB"),
                   rng.randint(5,28), rng.randint(6,10), group]
        multiplier = rng.uniform(.75,1.25)
        for cell in range(29 if subject == 24 else 30 + subject % 4):
            key = "cell%04d" % len(cells)
            depth = rng.randint(400,1200)
            cells.append([key, "s%02d" % subject, *factors, depth, rng.randint(260,360)])
            counts[0].append(key)
            for i, row in enumerate(counts[1:]):
                effect = 3 if (i == 0 and subject % 2) or (i == 1 and not subject % 2) else 1
                n = rng.gammavariate(1.7, multiplier*effect*depth/400)
                row.append(int(n) if i < 8 else int(i == 8 and subject < 6 and not subject % 2))
    metadata = root/(case+"-cells.tsv")
    genes = root/(case+"-counts.tsv")
    write(metadata, cells)
    write(genes, counts)
    return metadata, genes


def run(label, op, *params, expect=0):
    out = root/label
    proc = subprocess.run([args.java, "-jar", args.jar, "nebula", op, *params, "--out", out,
                           "--no-log", "--no-config"], text=True, capture_output=True, timeout=300)
    assert proc.returncode == expect, (label, proc.returncode, proc.stderr, proc.stdout)
    assert json.loads((out/"analysis-status.json").read_text())["exit_code"] == expect
    if expect:
        marker = {2: "FAIL2", 3: "SKIP3"}[expect]
        assert marker in proc.stderr and marker in (out/"WARNINGS.md").read_text()
        assert not list(out.glob("*.tsv"))
    return out


def compare(observed, reference, case):
    actual = tsv(observed)
    expected = tsv(reference)
    assert len(actual) == len(expected) == 9
    assert {row["gene"] for row in expected} == {"gene%02d" % i for i in range(9)}
    assert {"TRUE","FALSE"} == {row["significant"] for row in expected}
    assert all(math.isfinite(float(row["p_Condition"+case])) for row in expected)
    error = 0.
    for x, y in zip(actual, expected):
        assert x.keys() == y.keys()
        for key, value in y.items():
            if key in ("gene","gene_id","algorithm","convergence","significant") or value in (
                    "NA","NaN","Inf","-Inf"):
                assert x[key] == value, (key,x[key],value)
            else:
                a, b = float(x[key]), float(value)
                assert math.isclose(a,b,abs_tol=1e-10,rel_tol=1e-8), (x["gene"],key,a,b)
                error = max(error,abs(a-b))
    return dict(genes=len(expected), columns=len(expected[0]), max_abs_error=error,
                significant=sum(row["significant"]=="TRUE" for row in expected),
                algorithms=sorted({row["algorithm"] for row in expected}))


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--java", default="java")
parser.add_argument("--jar", type=Path, required=True)
parser.add_argument("--rscript", default="Rscript")
parser.add_argument("--work", type=Path, required=True)
parser.add_argument("--receipt", type=Path, required=True)
args = parser.parse_args()
root = args.work.resolve()
root.mkdir(parents=True)
reference = Path(__file__).resolve().with_name("reference.R")
report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
              reference_sha256=sha(reference), nebula="1.5.3", data="synthetic", comparisons={})
for condition, ratio in (("PTSD","0.8"), ("MDD","0.8")):
    meta, data = fixture(condition)
    options = ["--counts",data,"--cells",meta,"--condition",condition,"--ratio",ratio]
    prepared = run(condition+"-prepared","prepare",*options[:-2])
    assert [r["Channel"] for r in tsv(prepared/"channels.tsv") if r["retained"]=="false"] == ["s24"]
    assert [r["gene"] for r in tsv(prepared/"detection.tsv") if r["retained"]=="false"] == ["gene09"]
    assert len(tsv(prepared/"cells.tsv")) == 756
    if condition == "PTSD":
        run("missing-runtime","fit",*options,"--rscript",root/"absent-Rscript",expect=3)
        run("bad-ratio","prepare",*options[:-1],"1.2",expect=2)
    target = root/(condition+"-reference.tsv")
    subprocess.run([args.rscript, "--vanilla", reference, meta, data, condition, ratio, target],
                   check=True, timeout=240)
    fit = run(condition+"-fit","fit",*options,"--rscript",args.rscript)
    for f in ("detection.tsv","channels.tsv","counts.tsv","cells.tsv"):
        assert sha(prepared/f) == sha(fit/f), f
    report["comparisons"][condition] = compare(fit/"results.tsv",target,condition)
report["verified_exit_codes"] = [0,2,3]
assert report["jar_sha256"] == sha(args.jar)
with args.receipt.open("x",encoding="utf-8") as fp:
    print(json.dumps(report, indent=2, allow_nan=False), file=fp)
print(json.dumps(report["comparisons"]))
