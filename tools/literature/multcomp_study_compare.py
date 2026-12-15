"""Compare the packaged simultaneous tests with a direct original multcomp table."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        sha = hashlib.sha256()
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            sha.update(block)
        return sha.hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        rows = list(reader)
    if not rows or len(rows) != len({r["contrast"] for r in rows}):
        raise ValueError(f"Empty or repeated contrast labels in {path}")
    return {r["contrast"]: r for r in rows}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=("glht", "dunnett"))
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", required=True)
    p.add_argument("--version", required=True)
    p.add_argument("--seed", type=int, default=125)
    p.add_argument("--confidence", type=float, default=0.95)
    p.add_argument("--df", type=int, default=0)
    p.add_argument("--input", type=Path)
    for name in ("coefficients", "covariance", "contrasts"):
        p.add_argument("--" + name, type=Path)
    for name in ("response", "group", "control"):
        p.add_argument("--" + name)
    p.add_argument("--expected", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    dest = a.out / "result"
    options = ["--rscript", a.rscript, "--expected-version", a.version, "--seed", str(a.seed),
               "--confidence", str(a.confidence), "--out", str(dest.resolve()), "--no-config", "--no-log"]
    inputs = {}
    names = ["coefficients", "covariance", "contrasts", "df"] if a.operation == "glht" else ["input", "response", "group", "control"]
    for name in names:
        val = getattr(a, name)
        if val is None:
            p.error("--" + name + " is required for " + a.operation)
        if isinstance(val, Path):
            inputs[name] = digest(val)
            val = val.resolve()
        options += ["--" + name, str(val)]
    with (a.out / "cli.log").open("w", encoding="utf8") as log:
        subprocess.run([a.java, "-jar", str(a.jar.resolve()), "multcomp", a.operation + "-original", *options],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    observed = table(dest / "comparisons.tsv")
    expected = table(a.expected)
    if observed.keys() != expected.keys():
        raise ValueError(f"Contrast labels differ: {set(observed) ^ set(expected)}")
    fields = ("estimate", "std_error", "statistic", "p_value", "lower", "upper")
    largest = dict.fromkeys(fields, 0.0)
    for name in expected:
        for field in fields:
            x, y = float(observed[name][field]), float(expected[name][field])
            if not (math.isfinite(x) and math.isfinite(y)):
                raise ValueError(f"Nonfinite result for {name} {field}")
            largest[field] = max(largest[field], abs(x-y))
    record = dict(operation=a.operation, contrasts=len(expected), differences=largest, seed=a.seed,
                  inputs=inputs, jar_sha256=digest(a.jar), expected_sha256=digest(a.expected),
                  observed_sha256=digest(dest / "comparisons.tsv"), runtime=json.loads((dest / "runtime.json").read_bytes()))
    (a.out / "comparison.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf8")
    if any(d > 1e-8 for d in largest.values()):
        raise ValueError(f"Direct comparison differs by more than 1e-8: {largest}")


if __name__ == "__main__":
    main()
