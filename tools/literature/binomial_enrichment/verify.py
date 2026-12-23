# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify P144 selected tests, disclosed tissue rows and additional public counts against R."""
import argparse
import csv
import json
import math
from pathlib import Path
import random
import shutil
import subprocess

from reference import COLUMNS, SOURCES, workbook

HERE = Path(__file__).resolve().parent


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, values):
    with path.open("x", newline="", encoding="utf-8") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows([COLUMNS, *values])


def action(args, name, mode, path, code=0):
    folder = args.out / name
    cmd = [args.java, "-jar", args.jar, "study-stats", "binomial", "--source", mode,
           "--input", path, "--out", folder, "--no-config", "--no-log"]
    result = subprocess.run(cmd, timeout=150, capture_output=True)
    assert result.returncode == code, (name, result.stderr[-360:])
    assert json.loads((folder / "analysis-status.json").read_text(encoding="utf-8"))["exit_code"] == code
    if code:
        warnings = (folder / "WARNINGS.md").read_text(encoding="utf-8")
        assert ("FAIL2" if code == 2 else "SKIP3") in warnings and not list(folder.glob("*.tsv"))
    return folder


def simulate():
    rng = random.Random(144)
    examples = []
    for i in range(1200):
        size = rng.randint(1, 110)
        x = rng.randint(0, size)
        prob = rng.choice(["0", "1", "1/2", "1/100", "7/16", "0.9", "0.03", ".377"])
        alt = ["greater", "less", "two.sided", "strict.greater"][i % 4]
        examples.append(["group" + str(i % 7), "v" + str(i), x, size, prob, alt, 200, "none", "NA", "NA", "NA"])
    for x in [0, 1, 2, 3, 10]:
        examples.append(["gate", "b" + str(x), x, 10, "1/10", "greater", 5, "p144", "NA", "NA", "NA"])
    return examples


def index(row):
    return row["family"], row["id"]


def check_r(args, name, path, folder):
    output = args.out / (name + "-control.tsv")
    version = subprocess.check_output([args.rscript, "--vanilla", HERE / "reference.R", path, output],
                                      text=True, timeout=180).strip()
    tests = rows(folder / "results.tsv")
    lookup = {index(r): r for r in tests}
    base = rows(output)
    assert len(lookup) == len(base) == len(tests)
    errors = {"p": 0.0, "q": 0.0}
    for reference in base:
        t = lookup[index(reference)]
        for key in errors:
            if key == "p" and t["state"] == "SUPPRESSED":
                assert t["p"] == t["log_p"] == t["odds_ratio"] == t["reported_or"] == "NA"
                continue
            x, y = float(t[key]), float(reference[key])
            assert math.isfinite(x) and math.isclose(x, y, rel_tol=1e-10), (index(t), key, x, y)
            errors[key] = max(errors[key], abs(x-y) / y if y else 0)
        if t["q_lt_0.05"] != "BOUNDARY":
            assert (t["q_lt_0.05"] == "true") == (float(reference["q"]) < .05)
    return version, errors


def verify(args):
    expected = workbook(args.workbook)
    canonical = args.out / "independent.tsv"
    write(canonical, expected)
    published = action(args, "published", "p144", args.workbook)
    assert rows(canonical) == rows(published / "input.tsv")
    replay = action(args, "replay", "table", published / "input.tsv")
    for name in ["input.tsv", "families.tsv", "results.tsv"]:
        assert (published / name).read_bytes() == (replay / name).read_bytes()
    summaries = rows(published / "families.tsv")
    assert [[int(v) for k, v in row.items() if k != "family"] for row in summaries] == [
        [138,6375,138,0,0,138,0,0,0], [26,26,18,0,8,0,0,10,0]]
    data = rows(published / "results.tsv")
    sites = [t for t in data if t["family"] == "P144_T2"]
    tissues = [t for t in data if t["family"] == "P144_T4"]
    assert len(sites) == 138 and len(tissues) == 26
    assert all(r["p_check"] == r["q_check"] == "MATCH" for r in sites)
    assert sum(r["p_check"] == r["or_check"] == "MATCH" for r in tissues) == 18
    assert all(math.isclose(float(t["odds_ratio"]), float(t["reported_or"]), rel_tol=1e-10)
               for t in tissues if t["state"] == "TESTED")
    delta = [t["id"] for t in tissues if t["q_check"] == "DIFFERENCE"]
    assert len(delta) == 10
    info = (published / "WARNINGS.md").read_text(encoding="utf-8")
    for token in ["SUPPRESSED", "DIFFERENCE", "PARTIAL FAMILY", "6,375", "91/2351"]:
        assert token in info
    other = HERE / "public-counts.tsv"
    public = action(args, "public-counts", "table", other)
    examples = {t["family"]: float(t["p"]) for t in rows(public / "results.tsv")}
    assert examples["R011"] < 1e-15 and examples["R011_two_sided"] < 1e-15
    assert examples["P202"] < 2.2e-16
    assert math.isclose(examples["P126"], 2/256) and math.isclose(examples["P126_upper"], 1/256)
    assert next(t for t in rows(public / "results.tsv") if t["family"] == "P126")["p_check"] == "DIFFERENCE"
    cases = simulate()
    test = args.out / "synthetic.tsv"
    write(test, cases)
    synthetic = action(args, "synthetic", "table", test)
    errors = {}
    versions = set()
    for name, path, folder in [("study", canonical, published), ("additional", other, public),
                               ("controls", test, synthetic)]:
        version, errors[name] = check_r(args, name, path, folder)
        versions.add(version)
    assert len(versions) == 1
    action(args, "wrong", "p144", canonical, 2)
    action(args, "missing", "table", args.out / "missing.tsv", 3)
    invalid = args.out / "duplicate.tsv"
    write(invalid, [*cases, cases[0]])
    action(args, "invalid", "table", invalid, 2)
    return dict(inputs=SOURCES, r=versions.pop(), source_position_rows=len(sites), tissue_rows=len(tissues),
                tissue_disclosed=18, suppressed=8, tissue_q_differences=delta, families=summaries,
                public_counts=examples, synthetic_comparisons=len(cases), max_relative_error=errors,
                exact_table_replay=True, exit_checks=[2,3,2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions before verification")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["jar", "workbook", "out"]:
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    options = parser.parse_args()
    for tool in [options.java, options.rscript]:
        if not shutil.which(tool):
            parser.exit(3, f"SKIP3. Install the required runtime where allowed or provide its location for {tool}.\n")
    options.out.mkdir(parents=True, exist_ok=False)
    print(json.dumps(verify(options), indent=2))
