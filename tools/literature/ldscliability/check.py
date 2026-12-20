"""Validate ldsc-tools liability against the original Python functions and public aggregate results."""
import argparse
import collections
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

CORE = "676625e556d94dae08c8b31c9426e84ee74acd6d8689f87f76d898a551ed010e"
UKB = "46734c3b830c55fac00098759b8112ed0a8c749aca522abb9265dc5b2ca7cdae"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path, header, data):
    with path.open("w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


def convert(args, folder, mode, prevalence, header, data):
    traits = folder / (mode + "-prevalence.tsv")
    source = folder / (mode + "-observed.tsv")
    out = folder / mode
    table(traits, "trait sample_prev population_prev", prevalence)
    table(source, header, data)
    subprocess.run([args.java, "-jar", args.jar.resolve(), "ldsc-tools", "liability", "--input", source,
                    "--format", mode, "--prevalence", traits, "--out", out],
                   cwd=folder, check=True)
    assert json.loads((out / "analysis-status.json").read_text())["exit_code"] == 0
    with (out / "converted.tsv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def ukb(args, folder):
    with gzip.open(args.topline, "rt", encoding="utf-8") as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    assert len(records) == len({r["phenotype"] for r in records}) == 4178
    traits, estimates, confidence = [], [], collections.Counter()
    for r in records:
        name = r["phenotype"]
        assert r["isBinary"] in ("TRUE", "FALSE")
        p = "QT"
        if r["isBinary"] == "TRUE":
            p = r["prevalence"]
            cases, controls = int(r["n_cases"]), int(r["n_controls"])
            assert abs(float(p) - cases / (cases + controls)) < 1e-14
            confidence[r["confidence"]] += 1
        traits.append([name, p, p])
        estimates.append([name, r["h2_observed"], r["h2_observed_se"]])
    assert sum(confidence.values()) == 3600
    rows = convert(args, folder, "h2", traits, "trait h2 se", estimates)
    maximum = collections.defaultdict(float)
    negative = 0
    for source, row in zip(records, rows, strict=True):
        assert source["phenotype"] == row["trait1"] and row["statistic"] == "h2"
        group = "binary" if source["isBinary"] == "TRUE" else "quantitative"
        if group == "quantitative":
            assert float(row["factor"]) == 1
        if float(row["observed"]) < 0:
            negative += group == "binary"
            assert "H2_OUTSIDE_RANGE" in row["flag"]
        for suffix in ("", "_se"):
            assert float(row["observed" + suffix]) == float(source["h2_observed" + suffix])
            error = abs(float(row["converted" + suffix]) - float(source["h2_liability" + suffix]))
            assert error < 1e-12, (row["trait1"], error)
            key = group + "_h2" + suffix
            maximum[key] = max(maximum[key], error)
    return dict(rows=len(rows), binary_confidence=dict(confidence), negative_binary=negative,
                max_abs_error=dict(maximum))


def pairs(args, folder, upstream):
    # Synthetic controls cover ascertainment, tails, QT in either position and signed covariances.
    states = [(None, None), (.5, .5), (.2, .05), (.447, .01), (.01, .3), (.7, .4),
              (.047, .001), (.95, .975), (.25, 1e-20), (None, None)]
    traits = [(f"t{i}", p or "QT", k or "QT") for i, (p, k) in enumerate(states)]
    inputs, expected = [], []
    for n, (i, j) in enumerate(itertools.combinations(range(len(states)), 2), 1):
        p1, k1 = states[i]
        p2, k2 = states[j]
        a, b = traits[i][0], traits[j][0]
        c = (-1) ** n * .03
        inputs.append([a, b, .25, .02, .15, .03, c, .01, n, "OK"])
        for name, p, k, value, se in [(a,p1,k1,.25,.02), (b,p2,k2,.15,.03)]:
            f = upstream.h2_obs_to_liab(1., math.nan if p is None else p, math.nan if k is None else k)
            expected.append((name, ".", "h2", n, f, value * f, se * f))
        f = upstream.gencov_obs_to_liab(1., p1, p2, k1, k2)
        expected.append((a, b, "gcov", n, f, c * f, .01 * f))
    header = "trait1 trait2 h2_1 h2_1_se h2_2 h2_2_se gcov gcov_se pair status"
    rows = convert(args, folder, "pairs", traits, header, inputs)
    errors = collections.defaultdict(float)
    for r, (a, b, statistic, n, f, value, se) in zip(rows, expected, strict=True):
        assert (r["trait1"], r["trait2"], r["statistic"], int(r["pair"])) == (a,b,statistic,n)
        for key, wanted in [("factor", f), ("converted", value), ("converted_se", se)]:
            error = abs(float(r[key]) - float(wanted))
            assert error <= 1e-12, (a, b, key, error)
            errors[key] = max(errors[key], error)
    return dict(pairs=len(inputs), statistics=len(rows), max_abs_error=dict(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "ldsc", "topline", "report"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run Python without -O so verification assertions are active")
    core = args.ldsc / "ldscore/regressions.py"
    assert sha(core) == CORE and sha(args.topline) == UKB
    sys.path.insert(0, str(args.ldsc.resolve()))
    from ldscore import regressions
    assert core.samefile(regressions.__file__)
    with tempfile.TemporaryDirectory() as tmp:
        result = dict(jar_sha256=sha(args.jar), source_sha256=CORE, topline_sha256=UKB,
                      ukb=ukb(args, Path(tmp)), upstream=pairs(args, Path(tmp), regressions))
    with args.report.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(result)


if __name__ == "__main__":
    main()
