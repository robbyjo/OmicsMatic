# SPDX-License-Identifier: GPL-3.0-or-later
"""Stress-test P211's covariate count with equivalent simulated adjustment spaces."""
import argparse
import csv
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from verify import read, require, sha


def design():
    rng = random.Random(39332408)
    for i in range(960):
        copy = 1 if i < 45 else 3 if i < 104 else 2
        sex, age, array = rng.randrange(2), rng.uniform(40, 70), rng.randrange(2)
        pcs = [rng.gauss(0, 1) for _ in range(40)]
        eta = -2 + 1.3*(copy == 1) - .2*(copy == 3) + .4*sex - .3*array + .32*pcs[2] + .05*(age-55)
        case = int(rng.random() < 1/(1+math.exp(-eta)))
        yield [copy, case, sex, age, array, *pcs]


def fit(args, root, transform):
    path = root / ("scaled.tsv" if transform else "original.tsv")
    cov = ["sex", "age", "array"] + [f"pc{i+1}" for i in range(40)]
    with path.open("x", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["cn", "case", *cov])
        for row in design():
            if transform:
                row[3] = (row[3]-55)/10
                row[5:] = [(1 if i % 2 else -1)*v/(1000+i) for i, v in enumerate(row[5:][::-1])]
            writer.writerow(row)
    out = path.with_suffix("")
    subprocess.run([args.java, "-jar", args.jar, "logistf", "cnv", "--binary", "case",
                    "--binary-covariates", ",".join(cov), "--trait-count", "117", "--input", path,
                    "--out", out, "--no-log", "--no-config"], timeout=600, check=True)
    return read(out/"models.tsv"), read(out/"selected.tsv")


def check(a, b):
    for rows, chosen in (a, b):
        require([r["model"] for r in rows] == ["M", "U", "DEL", "DUP"], "Unexpected models")
        require([int(r["n"]) for r in rows] == [960, 960, 901, 915], "Wrong carrier exclusion")
        require(len(chosen) == 1, "Expected one selected model")
        require(chosen[0]["model"] == min(rows, key=lambda r: float(r["p_value"]))["model"],
                "Selection is inconsistent with model P values")
    errors = {}
    for left, right in zip(a[0] + a[1], b[0] + b[1], strict=True):
        for key in left:
            if key in ("estimate", "std_error", "lower95", "upper95", "p_value", "log_p_value"):
                delta = abs(float(left[key]) - float(right[key]))
                require(math.isfinite(delta) and delta < 1e-6, f"{key} changed by {delta}")
                errors[key] = max(errors.get(key, 0), delta)
            else:
                require(left[key] == right[key], f"Unexpected change to {key}")
    return {"models": 4, "winner": a[1][0]["model"], "max_abs_difference": errors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not args.jar.is_file() or not shutil.which(args.java):
        print("SKIP3. Supply an executable JAR and Java.", file=sys.stderr)
        return 3
    try:
        with TemporaryDirectory(dir=args.output.parent) as d:
            result = check(fit(args, Path(d), False), fit(args, Path(d), True))
        result.update(jar_sha256=sha(args.jar), seed=39332408, observations=960,
                      covariates=43, verifier_sha256=sha(Path(__file__)))
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2, allow_nan=False)
            stream.write("\n")
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check the model diagnostics and output path.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
