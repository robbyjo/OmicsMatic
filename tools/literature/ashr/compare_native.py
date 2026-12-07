"""Compare packaged Gaussian ashr analyses to tables exported by original_benchmarks.R."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def number(value):
    return math.nan if value == "NA" else float(value)


def compare(left, right):
    with left.open() as lf, right.open() as rf:
        lhs = csv.DictReader(lf, delimiter="\t")
        rhs = csv.DictReader(rf, delimiter="\t")
        assert lhs.fieldnames == rhs.fieldnames, (left.name, lhs.fieldnames, rhs.fieldnames)
        key, *fields = lhs.fieldnames
        stats = {f: {"max_absolute_difference": 0., "nonfinite_disagreements": 0} for f in fields}
        n = 0
        for a, b in zip(lhs, rhs, strict=True):
            assert a[key] == b[key], (left.name, n, a[key], b[key])
            n += 1
            for field in fields:
                x, y = number(a[field]), number(b[field])
                s = stats[field]
                if math.isfinite(x) and math.isfinite(y):
                    s["max_absolute_difference"] = max(s["max_absolute_difference"], abs(x - y))
                elif not (x == y or math.isnan(x) and math.isnan(y)):
                    s["nonfinite_disagreements"] += 1
        return {"rows": n, "fields": stats}


def compact_weights(table):
    fields = table["fields"].values()
    return {"rows": table["rows"], "components": len(fields),
            "max_absolute_difference": max(s["max_absolute_difference"] for s in fields),
            "nonfinite_disagreements": sum(s["nonfinite_disagreements"] for s in fields)}


def run_case(args, case, mode):
    reference = args.original / case
    meta = json.loads((reference / "case.json").read_text())
    effect_file = meta["input"] + ".tsv"
    effects = args.inputs / effect_file
    if not effects.is_file():
        effects = args.original / effect_file
    target = args.output / (case + "-" + mode)
    cmd = [args.java, "-Xmx2g", "-jar", str(args.jar), "ashr", mode, "--input", str(effects),
           "--out", str(target), "--responsibilities", "true"]
    if (reference / "intervals.tsv").is_file():
        cmd += ["--ci-level", "0.95"]
    if mode == "posterior":
        cmd += ["--prior-file", str(reference / "prior.tsv")]
    else:
        for opt, value in dict(meta["options"]).items():
            option = {"mixcompdist": "family", "method": "method"}[opt]
            cmd += ["--" + option, value]
    log = args.output / (case + "-" + mode + ".log")
    with log.open("x") as out:
        proc = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, timeout=900)
    result = {"exit": proc.returncode}
    if proc.returncode:
        return result
    result["results"] = compare(reference / "results.tsv", target / "results.tsv")
    result["prior"] = compare(reference / "prior.tsv", target / "fitted-prior.tsv")
    result["weights"] = compact_weights(compare(reference / "weights.tsv", target / "responsibilities.tsv"))
    if (reference / "intervals.tsv").is_file():
        result["intervals"] = compare(reference / "intervals.tsv", target / "credible-intervals.tsv")
    with (target / "likelihood.tsv").open() as table:
        row = next(csv.DictReader(table, delimiter="\t"))
    result["likelihood"] = {}
    for field, value in row.items():
        x, y = number(str(meta[field])), number(value)
        result["likelihood"][field] = {
            "absolute_difference": abs(x-y) if math.isfinite(x) and math.isfinite(y) else None,
            "nonfinite_disagreement": math.isfinite(x) != math.isfinite(y) or
                (not math.isfinite(x) and not math.isfinite(y) and
                 not (x == y or math.isnan(x) and math.isnan(y)))}
    return result


def assess(summary):
    """Check source agreement of every profile without discarding failed runs."""
    failures = []
    for name, result in summary["profiles"].items():
        if result["exit"] != 0:
            failures.append(name + " exited " + str(result["exit"]))
            continue
        fixed = name.endswith("-posterior")
        for table in ("results", "prior", "intervals"):
            for field, stat in result.get(table, {}).get("fields", {}).items():
                if table == "intervals":
                    limit = 0.001  # source root-finding absolute tolerance
                elif fixed:
                    limit = 1e-10
                elif table == "prior":
                    limit = 1e-5
                elif field in ("qvalue", "svalue"):
                    limit = 1e-4  # row-specific cumulative mean can differ at near ties
                else:
                    limit = 1e-6
                if stat["max_absolute_difference"] > limit or stat["nonfinite_disagreements"]:
                    failures.append(f"{name} {table}/{field} exceeds {limit}")
        weights = result["weights"]
        if weights["max_absolute_difference"] > (1e-10 if fixed else 1e-5) or weights["nonfinite_disagreements"]:
            failures.append(name + " component weights")
        for field, stat in result["likelihood"].items():
            if stat["nonfinite_disagreement"] or (stat["absolute_difference"] or 0) > 1e-4:
                failures.append(f"{name} {field}")
    return {"status": "PASS" if not failures else "FAIL", "failures": failures,
            "complete_profile_pairs": len(summary["profiles"]),
            "observation_comparisons_including_repeated_analyses": sum(
                r["results"]["rows"] for r in summary["profiles"].values() if "results" in r)}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "original", "inputs", "output"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    summary = {"jar_sha256": hashlib.file_digest(args.jar.open("rb"), "sha256").hexdigest(), "profiles": {}}
    for case in ("vignette-spiky", "vignette-spiky-normal", "vignette-bignormal", "vignette-bignormal-normal",
                 "halfuniform", "positive-uniform", "negative-uniform", "fixed-normal", "fixed-uniform",
                 "missing", "zero-se", "pasilla-deseq2", "pasilla-finite"):
        for mode in (("posterior",) if case.startswith("fixed-") else ("fit", "posterior")):
            result = run_case(args, case, mode)
            summary["profiles"][case+"-"+mode] = result
            print(case, mode, result["exit"], flush=True)
            (args.output / "comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    summary["assessment"] = assess(summary)
    (args.output / "comparison.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return int(summary["assessment"]["status"] != "PASS")


if __name__ == "__main__":
    sys.exit(main())
