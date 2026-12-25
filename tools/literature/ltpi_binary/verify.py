"""Compare packaged LTPI scores and configuration moments against the pinned Python release."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

from reference import unpack


def table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def compare(ref, actual):
    expected, observed = table(ref), table(actual)
    assert expected[0] == observed[0] and 1 < len(expected) == len(observed)
    comparisons = 0
    worst = 0
    for a, b in zip(expected[1:], observed[1:]):
        assert len(a) == len(b) == len(expected[0])
        for column, x, y in zip(expected[0], a, b):
            if column in ("IID", "CONF"):
                assert x == y, (column, x, y)
            else:
                error = abs(float(x) - float(y))
                assert error <= 1e-10, (column, x, y, error)
                worst = max(worst, error)
                comparisons += 1
    return dict(rows=len(expected)-1, numbers=comparisons, max_abs_error=worst,
                sha256=hashlib.sha256(actual.read_bytes()).hexdigest())


def verify(jar, java, archive, work):
    work.mkdir()
    src = work / "release"
    unpack(archive, src)
    example = src / "example"
    checked = {}

    def run(args, logfile, code=0):
        with logfile.open("wb") as output:
            result = subprocess.run(list(map(str, args)), cwd=work, stdout=output, stderr=subprocess.STDOUT)
        if result.returncode != code:
            raise RuntimeError(logfile.read_text(encoding="utf8", errors="replace")[-2400:])

    cli = [java, "-jar", jar, "ltpi"]
    ref = [sys.executable, "-B", Path(__file__).resolve().with_name("reference.py"), src]

    def case(name, seed, draws, custom=None, rint=False):
        directory = work / name
        directory.mkdir()
        if custom:
            for filename, body in custom.items():
                (directory / filename).write_text(body, encoding="utf8")
        inputs = directory if custom else example
        flags = ["--bin", inputs / "binput.txt", "--prevalence", inputs / "prevalence.txt",
                 "--gencov", inputs / "genetic_covariance_bin.txt", "--nsample", draws]
        if custom and "env.tsv" in custom:
            flags.extend(["--envcov", inputs / "env.tsv"])
        if rint:
            flags.append("--rint")
        upstream = directory / "original"
        native = directory / "fit"
        run([*ref, seed, *flags, "--out", upstream], directory / "upstream.log")
        run([*cli, "binary", *flags, "--seed", seed, "--out", native], directory / "native.log")
        result = dict(seed=seed, nsample=draws, rint=rint)
        for suffix in ("config_summary", "ltpi_scores.gz"):
            result[suffix] = compare(directory / ("original." + suffix), native / ("result." + suffix))
        if not custom:
            q = ["--con", example / "qinput.txt", "--gencov", example / "genetic_covariance_con.txt"]
            run([*ref, seed, *q, "--bout", upstream, "--out", directory / "update"], directory / "update.log")
            run([*cli, "quantitative", *q, "--bout", native / "result", "--out", directory / "quantitative"],
                directory / "quantitative.log")
            result["quantitative"] = compare(directory / "update.ltpi_scores.gz",
                                             directory / "quantitative/ltpi_scores.tsv")
        checked[name] = result

    case("archived", 143, 50000)
    case("archived_ranks", 301, 3000, rint=True)
    case("single", 147, 12, {"binput.txt": "IID\tT\n001\t1\n002\tX\n003\t0\n",
         "prevalence.txt": "TID prev\nT 0.05\n", "genetic_covariance_bin.txt": "T\n0.5\n"})
    panel = {"binput.txt": ("IID\tB\tC\tT\n007\t0\t1\t0\n010\t1\t1\t1\n011\t0\t1\t0\n"
                            "012\tNA\t1\tX\n013\t\tX\t\n014\t0\t0\t1\n015\t1\t0\t0\n"),
             "prevalence.txt": "TID prev\nskip NA\nT 0.18\nC 0.32\nB 0.42\n",
             "genetic_covariance_bin.txt": "C\tB\tT\n0.36\t0.035\t-0.06\n0.035\t0.3\t0.1\n-0.06\t0.1\t0.24\n",
             "env.tsv": "B\tT\tC\n0.7\t-0.025\t0.06\n-0.025\t0.76\t0.07\n0.06\t0.07\t0.64\n"}
    case("signed", 4294967295, 8192, panel)
    case("signed_ranks", 0, 7777, panel, rint=True)
    # Ensure failed and skipped analyses cannot produce a usable score pair.
    for name, source, code in [("wrong_target", example / "binput.txt", 2), ("missing", work / "absent", 3)]:
        target = work / name
        run([*cli, "binary", "--bin", source, "--prevalence", example / "prevalence.txt",
             "--gencov", example / "genetic_covariance_bin.txt", "--pi", "trait_C", "--out", target],
            work / (name + ".log"), code)
        assert not list(target.glob("result.*"))
        assert json.loads((target / "analysis-status.json").read_text())["exit_code"] == code
        assert ("FAIL2" if code == 2 else "SKIP3") in (target / "WARNINGS.md").read_text(encoding="utf8")
    (work / "comparison.json").write_text(json.dumps(checked, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    for flag in ["--jar", "--archive", "--work"]:
        parser.add_argument(flag, type=Path, required=True)
    args = parser.parse_args()
    verify(args.jar.resolve(), args.java, args.archive.resolve(), args.work.resolve())
