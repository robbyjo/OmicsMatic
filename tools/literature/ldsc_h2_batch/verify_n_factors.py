#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline h2-batch N-factor comparison against the 72 committed CBIIT LDSC Hsq controls."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

FIXTURES = Path(__file__).resolve().parents[3] / "src/test/resources/org/jlinalg/xwas/ldsc-hsq"
COMMIT = "6c673952cee74bd5c57aef1555a03b1c015399a0"
ABS, REL = 2e-13, 2e-9  # LdscHeritabilityTest, additive tolerance
TRAITS = ("adjusted", "manual")
FIELDS = dict(h2="h2", se="h2_se", observed_h2="h2", observed_se="h2_se",
              intercept="intercept", intercept_se="intercept_se", mean_chisq="mean_chi",
              lambda_gc="lambda_gc", ratio="ratio", ratio_se="ratio_se",
              coefficient="coefficient", coefficient_se="coefficient_se")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def write(path, header, rows):
    with path.open("x", encoding="ascii", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def fixtures():
    provenance = json.loads((FIXTURES / "PROVENANCE.json").read_text(encoding="utf-8"))
    require(provenance["commit"] == COMMIT, "Unexpected LDSC source revision")
    hashes = {}
    for name in ("models.tsv", "inputs.tsv", "expected.tsv"):
        hashes[name] = sha256((FIXTURES / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        require(hashes[name] == provenance["files"][name]["sha256"], "Restore the original " + name)
    models = read(FIXTURES / "models.tsv")
    inputs, expected = defaultdict(list), defaultdict(dict)
    for row in read(FIXTURES / "inputs.tsv"):
        rows = inputs[row["id"]]
        require(int(row["row"]) == len(rows), "Unexpected fixture row order")
        rows.append(row)
    for r in read(FIXTURES / "expected.tsv"):
        expected[r["id"]][r["field"], int(r["first"]), int(r["second"])] = r["value"]
    require([m["id"] for m in models] == [f"C{i:03d}" for i in range(72)] and
            set(inputs) == set(expected) == {m["id"] for m in models}, "Incomplete Hsq fixtures")
    return hashes, models, inputs, expected


def run(args, folder, model, rows, factor, deadline):
    write(folder / "panel.tsv", "CHR SNP BP L2 W_L2",
          ((1, "rs" + r["row"], i, r["ld_score"], r["weight_ld_score"]) for i, r in enumerate(rows, 1)))
    write(folder / "traits.tsv", "trait file", ((t, t + ".tsv") for t in TRAITS))
    # Reverse the factor table to verify trait matching independently of row order.
    write(folder / "factors.tsv", "trait n_factor", [("manual", 1), ("adjusted", factor)])
    for trait, divisor in zip(TRAITS, (factor, 1)):
        write(folder / (trait + ".tsv"), "SNP Z N",
              (("rs" + r["row"], math.sqrt(float(r["chi_square"])), float(r["n"]) / divisor)
               for r in reversed(rows)))
    step, intercept = model["two_step"], model["intercept"]
    cmd = [args.java, "-jar", args.jar, "ldsc-tools", "h2-batch", "--traits", "traits.tsv",
           "--reference", "panel.tsv", "--m", str(int(float(model["reference_variants"]))),
           "--n-blocks", model["blocks"], "--two-step", "off" if step == "None" else step,
           "--intercept-h2", "free" if intercept == "None" else intercept,
           "--n-factors", "factors.tsv", "--audit-variants", "yes", "--out", "result",
           "--no-log", "--no-config"]
    budget = min(30, deadline - time.monotonic())
    require(budget > 0, "Five-minute comparison budget exhausted")
    proc = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, errors="replace", timeout=budget)
    if proc.returncode:
        msg = f"{model['id']} exited {proc.returncode}. {(proc.stdout + proc.stderr)[-1500:]}"
        if proc.returncode == 3:
            raise FileNotFoundError(msg)
        raise ValueError(msg)
    return folder / "result"


def compare(result, model, rows, expected, factor):
    case = model["id"]
    blocks = int(model["blocks"])
    m = int(float(model["reference_variants"]))
    step = None if model["two_step"] == "None" else float(model["two_step"])
    fixed = None if model["intercept"] == "None" else float(model["intercept"])
    mean = math.fsum(float(r["n"]) for r in rows) / len(rows)
    stage = [step is None or float(r["chi_square"]) < step for r in rows]
    reports = {}
    for table, count in (("traits", 1), ("sample-sizes", 1), ("estimates", 1),
                         ("deletes", blocks), ("variants", len(rows))):
        data = read(result / (table + ".tsv"))
        require([r["trait"] for r in data] == [t for t in TRAITS for _ in range(count)],
                f"{case} {table} roster or length")
        if table == "sample-sizes":
            require(list(data[0]) == "trait retained n_factor mean_input_n mean_effective_n".split(),
                    f"{case} sample size columns")
        for r in data:
            del r["trait"]
        if table != "sample-sizes":
            require(data[:count] == data[count:], f"{case} {table} differs from manual scaling")
        reports[table] = data

    errors = defaultdict(float)
    sizes = []
    numbers = missing = 0

    def check(name, actual, reference, sample=False):
        nonlocal numbers, missing
        if reference in ("NA", "None"):
            require(actual == "NA", f"{case} {trait} {name} expected NA, got {actual}")
            missing += 1
            return
        a, b = float(actual), float(reference)
        delta = abs(a - b)
        require(math.isfinite(a) and math.isfinite(b) and delta <= ABS + REL * max(abs(a), abs(b)),
                f"{case} {trait} {name} expected {b}, got {a}")
        if sample:
            sizes.append(delta)
        else:
            errors[name] = max(errors[name], delta)
        numbers += 1

    for i, trait in enumerate(TRAITS):
        status, n, fit = (reports[t][i] for t in ("traits", "sample-sizes", "estimates"))
        require(status["status"] == "OK" and int(status["retained"]) == int(n["retained"]) == len(rows)
                and int(status["step1_rows"]) == sum(stage) and int(status["blocks"]) == blocks
                and all(int(status[k]) == 0 for k in ("missing_trait", "outside_panel", "chisq_filtered")),
                f"{case} {trait} membership counts")
        adjustment = factor if i == 0 else 1
        require(float(n["n_factor"]) == adjustment and fit["scale"] == "observed" and
                float(fit["factor"]) == 1 and float(fit["reference_m"]) == m, f"{case} {trait} scale")
        check("mean_input_n", n["mean_input_n"], mean / adjustment, True)
        check("mean_effective_n", n["mean_effective_n"], mean, True)
        check("mean_n", fit["mean_n"], mean, True)
        for column, field in FIELDS.items():
            check(column, fit[column], expected[field, 0, 0])
        for j, r in enumerate(rows):
            v = reports["variants"][i * len(rows) + j]
            require(v["snp"] == "rs" + r["row"] and v["status"] == "RETAINED" and
                    v["stage1"] == str(stage[j]).lower(), f"{case} {trait} SNP or stage at row {j}")
            check("chisq", v["chisq"], r["chi_square"])
        for b in range(blocks):
            delete = reports["deletes"][i * blocks + b]
            require(int(delete["block"]) == b + 1 and
                    int(delete["start"]) == int(expected["separator", b, 0]) and
                    int(delete["end"]) == int(expected["separator", b + 1, 0]),
                    f"{case} {trait} block {b + 1} boundaries")
            for j, field in enumerate(("h2", "intercept")):
                check("delete_" + field, delete[field], expected["delete", b, j])
    return dict(intercept=fixed, two_step=step, m=m, n_factor=factor, retained=len(rows),
                step1_rows=sum(stage), blocks=blocks, mean_input_n=mean / factor, mean_effective_n=mean,
                checked_numbers=numbers, checked_na=missing, maximum_absolute_errors=dict(errors),
                maximum_sample_size_error=max(sizes), identical_manual_fit=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.java = Path(shutil.which(args.java) or args.java).resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    hashes, models, inputs, expected = fixtures()
    args.out.mkdir(parents=True, exist_ok=False)
    reports, errors = {}, defaultdict(float)
    deadline = time.monotonic() + 300
    for i, model in enumerate(models):
        key = model["id"]
        # Exercise each adjustment direction within every six-model family.
        factor = 2 if (i + i // 6) % 2 == 0 else .5
        with tempfile.TemporaryDirectory(dir=args.out, prefix=key + "-") as tmp:
            result = run(args, Path(tmp), model, inputs[key], factor, deadline)
            report = compare(result, model, inputs[key], expected[key], factor)
        reports[key] = report
        for field, error in report["maximum_absolute_errors"].items():
            errors[field] = max(errors[field], error)
        if (i + 1) % 12 == 0:
            print(f"Verified {i + 1} of {len(models)} paired Hsq controls.", flush=True)
    totals = {k: sum(r[k] for r in reports.values()) for k in
              ("retained", "step1_rows", "blocks", "checked_numbers", "checked_na")}
    result = dict(synthetic=True, source_revision=COMMIT, fixture_sha256=hashes,
                  relative_tolerance=REL, absolute_tolerance=ABS, models=len(models), fits=2 * len(models),
                  retained_rows=2 * totals["retained"], step1_rows=2 * totals["step1_rows"],
                  delete_blocks=2 * totals["blocks"], checked_numbers=totals["checked_numbers"],
                  checked_na=totals["checked_na"], maximum_absolute_errors=dict(errors),
                  maximum_absolute_error=max(errors.values()),
                  maximum_sample_size_error=max(r["maximum_sample_size_error"] for r in reports.values()),
                  reports=reports)
    with (args.out / "comparison.json").open("x", encoding="utf-8", newline="\n") as dst:
        json.dump(result, dst, indent=2, sort_keys=True, allow_nan=False)
        dst.write("\n")
    print(f"PASS. Matched {result['fits']} fits, {result['retained_rows']} ordered SNP rows and "
          f"{result['delete_blocks']} block deletes. Maximum absolute error {max(errors.values()):.6g}.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. {exc}. Restore Java, the packaged JAR and committed fixtures. Check access.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, ArithmeticError, TypeError, csv.Error, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Check the Java build and fixture files. Retry with a new --out.", file=sys.stderr)
        sys.exit(2)
