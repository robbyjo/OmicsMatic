# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native two-component marker fits with mclust 6.1.4 on synthetic cases."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, header, records):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(header)
        writer.writerows(records)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def arguments(description, study=False):
    parser = argparse.ArgumentParser(description=description)
    for name in ("java", "jar", "work"):
        parser.add_argument("--"+name, type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--rscript", type=lambda p: Path(p).resolve(), required=not study)
    if study:
        ref = parser.add_mutually_exclusive_group(required=True)
        ref.add_argument("--spe", type=lambda p: Path(p).resolve())
        ref.add_argument("--prepared", type=lambda p: Path(p).resolve())
    args = parser.parse_args()
    for p in (args.jar, args.java, args.rscript):
        if p and not p.is_file():
            raise FileNotFoundError(2, "Missing dependency", str(p))
    args.work.mkdir(parents=True)
    return args


def reference(args, mode, data, seed, dest):
    require(args.rscript, "Supply --rscript for the original comparison")
    cmd = [args.rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R"),
           mode, data, dest, str(seed)]
    result = subprocess.run(cmd, cwd=args.work, text=True, capture_output=True, timeout=7200)
    if result.stderr:
        print(result.stderr, file=sys.stderr)
    if result.returncode == 3:
        sys.exit(3)
    require(result.returncode == 0, "Original R comparison failed")
    return dest


def execute(args, name, data, *options, code=0):
    dest = args.work/name
    cmd = [args.java, "-Xmx3g", "-jar", args.jar, "study-stats", "mclust-java",
           "--input", data, *options, "--out", dest, "--no-config", "--no-log"]
    result = subprocess.run(cmd, cwd=args.work, text=True, capture_output=True, timeout=3600)
    require(result.returncode == code, f"{name} exit {result.returncode}. {result.stderr[-350:]}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == code, "Incorrect status")
    if code:
        message = "SKIP3" if code == 3 else "FAIL2"
        require(message in (dest/"WARNINGS.md").read_text() and not any(dest.glob("*.tsv")),
                f"Unexpected result for {name}")
    return dest


def compare(dest, ref, n, posterior):
    data = read(dest/"results.tsv")
    control = read(ref/"summary.tsv")
    require(len(data) == len(control) > 0, "Missing marker summary")
    probabilities = iter(read(dest/"assignments.tsv")) if posterior else None
    max_delta = {}
    for index, (obs, expected) in enumerate(zip(data, control), 1):
        marker = obs["marker"]
        for key in ("marker", "model", "class1_n", "class2_n"):
            require(obs[key] == expected[key], f"{marker} {key} differs")
        for key in ("bic", "log_likelihood", "bic_E", "bic_V", "class1_mean", "class2_mean",
                    "signal", "noise", "snr", "log2_snr"):
            if expected[key] == "NA":
                require(obs[key] == "NA", f"{marker} {key} unexpected fit")
                continue
            error = abs(float(expected[key])-float(obs[key]))
            tolerance = 1e-6 if key.startswith("bic") or key == "log_likelihood" else 1e-10
            require(error <= tolerance, f"{marker} {key} differs by {error}")
            max_delta[key] = max(max_delta.get(key, 0), error)
        raw = (ref/f"{index}.bin").read_bytes()
        require(len(raw) == n and hashlib.sha256(raw).hexdigest() == obs["assignment_sha256"],
                f"Cell classifications differ for {marker}")
        require(raw.count(1) == int(obs["class1_n"]) and raw.count(2) == int(obs["class2_n"]),
                f"Class counts differ for {marker}")
        if posterior:
            with (ref/f"{index}.tsv").open() as stream:
                for i, (line, c) in enumerate(zip(stream, raw, strict=True)):
                    row = next(probabilities)
                    require((row["cell"], row["marker"], int(row["component"])) == (f"c{i}", marker, c),
                            f"{marker} cell {i} differs")
                    for key, value in zip(("posterior1", "posterior2"), line.strip().split("\t"), strict=True):
                        error = abs(float(row[key])-float(value))
                        require(error <= 1e-9, f"{key} differs at {marker} cell {i} by {error}")
                        max_delta[key] = max(max_delta.get(key, 0), error)
    require(not posterior or next(probabilities, None) is None, "Extra assignments")
    return dict(markers=len(data), assignments=len(data)*n, max_absolute_error=max_delta,
                sha256=sha(dest/"results.tsv"))


def check():
    args = arguments(__doc__)
    jar = sha(args.jar)
    rng = random.Random(144)
    cases = {}
    for n, seed in [(42, 220224), (2000, 220224), (2001, 220224), (8200, 42421)]:
        data = args.work/f"cells{n}.tsv"
        records = [(f"c{i}", rng.gauss(20+(i % 2)*4, 2), rng.gauss(5+(i % 2)*9, 1+(i % 2)*1.9),
                    rng.choice([5, 5, 5, 5, 6, 6, 7, 9, 9, 10]), rng.gauss(.1, .02)) for i in range(n)]
        table(data, ["id", "overlap", "signal", "tied", "single"], records)
        ref = reference(args, "synthetic", data, seed, args.work/f"ref{n}")
        dest = execute(args, f"fit{n}", data, "--seed", str(seed))
        cases[str(n)] = compare(dest, ref, n, True)
    bad = args.work/"constant.tsv"
    table(bad, ["id", "one"], [[i, 1] for i in range(5)])
    execute(args, "invalid", bad, code=2)
    execute(args, "missing", args.work/"missing.tsv", code=3)
    signed = args.work/"signed.tsv"
    table(signed, ["id", "signed"], [[i, i-10 if i < 5 else i+10] for i in range(10)])
    dest = execute(args, "negative", signed)
    require("nonpositive noise" in (dest/"WARNINGS.md").read_text()
            and math.isnan(float(read(dest/"results.tsv")[0]["log2_snr"])), "Nonpositive signal check")
    require(sha(args.jar) == jar, "JAR changed")
    report = dict(jar_sha256=jar, verifier_sha256=sha(Path(__file__)),
                  reference_sha256=sha(Path(__file__).with_name("reference.R")), cases=cases,
                  negative=dict(constant=2, missing=3, signed_warning=True),
                  environment=(ref/"environment.txt").read_text().splitlines())
    (args.work/"comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    print(f"Compared {sum(c['assignments'] for c in cases.values())} labels and both posterior columns.")


def main(fn):
    try:
        fn()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} and retry.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the inputs and choose a new work directory.", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main(check)
