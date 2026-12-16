# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java and wrapped MAPIT results with the original R and Rcpp source on synthetic GWAS."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess

if not __debug__:
    raise SystemExit("Keep assertions enabled.")


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(label, operation, *extra, code=0):
    dest = args.work / label
    cmd = [args.java, "-jar", args.jar, "mapit", operation, "--input", data,
           *extra, "--out", dest, "--no-config", "--no-log"]
    p = subprocess.run(cmd, capture_output=True, timeout=600, cwd=args.work, text=True)
    assert p.returncode == code, (label, p.returncode, p.stderr)
    status = json.loads((dest / "analysis-status.json").read_text())
    assert status["exit_code"] == code
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in p.stderr
        assert not list(dest.glob("*.tsv"))
    else:
        assert (dest / "WARNINGS.md").is_file()
    return dest


def synthetic():
    rng = random.Random(20261216)
    maf = [rng.uniform(.15, .48) for _ in range(48)]
    with data.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "trait"] + ["v" + str(i + 1) for i in range(len(maf))])
        for i in range(96):
            x = [(rng.random() < p) + (rng.random() < p) for p in maf]
            y = (2.5 * (x[1] - 2 * maf[1]) * (x[2] - 2 * maf[2])
                 + .5 * x[4] + rng.gauss(0, .8))
            w.writerow([f"S{i}", format(y, ".15g"), *x])


def check(key, actual, reference):
    a, b = float(actual), float(reference)
    assert math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-9), (key, a, b)
    errors[key] = max(errors.get(key, 0.), abs(a - b))


parser = argparse.ArgumentParser(description=__doc__)
for field in ("java", "jar", "rscript", "source", "work", "receipt"):
    parser.add_argument("--" + field, type=lambda x: Path(x).resolve(), required=True)
args = parser.parse_args()
args.work.mkdir(parents=True)
assert not args.receipt.exists()
pins = {
    "MAPIT.R": "1e3e8fe2863e03ca2c88c5fd5d9609da2cbfedad4267ac5eda90e6542539428b",
    "MAPIT.cpp": "e3c75b4e14ee0160b0d4a95b3db05de5c1fde98f3c6557d03a6aad34c910cc45",
}
for name, expected in pins.items():
    assert digest(args.source / name) == expected
data = args.work / "input.tsv"
synthetic()
native = run("java", "normal")
missing = run("missing", "benchmark", "--source", args.work / "absent", "--rscript", args.rscript, code=3)
invalid = run("invalid", "benchmark", "--source", args.source, "--rscript", args.rscript,
              "--threshold", "2", code=2)
wrapped = run("wrapped", "benchmark", "--source", args.source, "--rscript", args.rscript,
              "--test", "all")
reference = Path(__file__).resolve().with_name("reference.R")
refpath = args.work / "reference.tsv"
subprocess.run([args.rscript, "--vanilla", reference, args.source, data, refpath], check=True,
               cwd=args.work, timeout=600)
expected, direct, provider = rows(refpath), rows(native / "results.tsv"), rows(wrapped / "results.tsv")
assert len(expected) == len(direct) == 48 and len(provider) == 144
modes = ["normal", "hybrid", "davies"]
errors = {}
recalibrated = 0
for i, (e, fit) in enumerate(zip(expected, direct)):
    assert fit["marker"] == e["marker"] == f"v{i+1}" and fit["test"] == "normal"
    for column in ["estimate", "se", "pve", "p"]:
        check("java_" + column, fit[column], e["normal" if column == "p" else column])
    for j, mode in enumerate(modes):
        f = provider[j * len(expected) + i]
        assert f["marker"] == e["marker"] and f["test"] == mode
        check(mode, f["p"], e[mode])
        check("provider_pve", f["pve"], e["pve"])
    selected = float(e["normal"]) <= .05
    recalibrated += int(selected)
    check("switch", e["hybrid"], e["davies" if selected else "normal"])
assert 0 < recalibrated < len(expected)
for folder, methods in [(native, ["java-normal"]), (wrapped, modes)]:
    times = rows(folder / "runtime.tsv")
    assert [r["test"] for r in times] == methods
    assert all((r["samples"], r["markers"]) == ("96", "48")
               and math.isfinite(float(r["seconds"])) and float(r["seconds"]) >= 0 for r in times)
receipt = dict(jar_sha256=digest(args.jar), reference_sha256=digest(reference),
               verifier_sha256=digest(Path(__file__)), input_sha256=digest(data), sources=pins,
               versions=(wrapped/"versions.txt").read_text().splitlines(), samples=96, markers=48,
               modes=modes, hybrid_recalibrated=recalibrated, compared_native_fields=192,
               compared_wrapped_fields=288, max_absolute_errors=errors, runtime_rows=4,
               exits=[0, 2, 3], scope="synthetic quantitative scan, single-threaded standard source")
with args.receipt.open("x", encoding="utf8") as f:
    print(json.dumps(receipt, indent=2), file=f)
print(receipt)
