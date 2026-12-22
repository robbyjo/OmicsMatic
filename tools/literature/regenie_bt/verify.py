#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify Java case-control step 2 against the five original releases and base R."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from reference import CASES, FIXTURES, PIN, RELEASES, check_inputs, mask, sha

IDENTITY = ("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "N", "TEST")
NUMERIC = ("A1FREQ", "BETA", "SE", "CHISQ", "LOG10P")
# Independent implementations use different optimizers and stopping criteria.
# These are absolute regression limits for these specific printed Firth controls.
FIRTH_LIMIT = dict(BETA=2e-4, SE=3e-4, CHISQ=2e-5, LOG10P=1e-5)
SPECIAL = {"rare": "4.1.3", "p126": "2.2.4", "aou": "3.2.5"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    return sha(p.read_bytes())


def read(path):
    with path.open(encoding="utf-8") as f:
        header = f.readline().split()
        require(len(header) == len(set(header)) and set(IDENTITY + NUMERIC) <= set(header),
                f"Unexpected header in {path}")
        rows = []
        for line in f:
            fields = line.split()
            require(len(header) == len(fields), f"Wrong number of fields in {path}")
            rows.append(dict(zip(header, fields)))
    return rows


def printed(value):
    return 2e-8 + (0.51 * 10 ** (math.floor(math.log10(abs(value))) - 5) if value else 0)


def compare(expected, actual, scores, case, mode, threshold):
    require(len(actual) == len(expected) == (490 if case == "masked" else 500), f"Row count for {case}")
    corrected = 0
    maxima = {k: 0.0 for k in NUMERIC}
    beyond_print = {k: 0 for k in NUMERIC}
    for i, (e, a) in enumerate(zip(expected, actual)):
        for key in IDENTITY:
            require(e[key] == a[key], f"{case} row {i + 1} changed {key}")
        context = f"{case} {e['ID']}"
        initial = float(scores[i]["LOG10P"]) if mode != "none" else float(e["LOG10P"])
        require(abs(initial - float(a["SCORE_LOG10P"])) <= printed(initial), context + " original score")
        changed = mode != "none" and initial > -math.log10(threshold)
        label = ("FIRTH_APPROX" if mode == "firth-approx" else "FIRTH") if changed else "SCORE"
        require(a["CORRECTION"] == label, context + " wrong threshold decision")
        corrected += int(changed)
        for key in NUMERIC:
            x, y = float(e[key]), float(a[key])
            require(math.isfinite(x) and math.isfinite(y), context + " nonfinite " + key)
            error = abs(x - y)
            rounding = printed(x)
            limit = max(rounding, FIRTH_LIMIT.get(key, 0)) if changed else rounding
            require(error <= limit, f"{context} {key}: {y} vs {x}, error {error} exceeds {limit}")
            maxima[key] = max(maxima[key], error)
            beyond_print[key] += int(error > rounding)
    count = 0 if mode == "none" else {"rare": 245, "p126": 500}.get(case, 22)
    require(corrected == count, f"Check correction count for {case}")
    return dict(rows=len(actual), corrected=corrected, maxima=maxima, beyond_print={k: n for k, n in beyond_print.items() if n})


def verify_version(args, version, profile, masked):
    controls = args.controls / version
    rec = json.loads((controls / "provenance.json").read_bytes())
    require(rec["version"] == version and rec["script_sha256"] == digest(Path(__file__).with_name("reference.py"))
            and rec["fixtures_sha256"] == PIN and rec["archive_sha256"] == profile["linux"]["sha256"]
            and rec["executable_sha256"] == profile["linux"]["executable_sha256"], f"Bad provenance for {version}")
    cases = {k: v for k, v in CASES.items() if SPECIAL.get(k, version) == version}
    files = ["binary.loco", "commands.json"] + [k + ".regenie" for k in cases]
    require(rec["outputs"] == {k: digest(controls / k) for k in files}, f"Changed controls for {version}")
    scores = read(controls / "score.regenie")
    results = []
    for case, (order, mac, mode, back) in cases.items():
        dest = args.out / (version + "-" + case)
        source = masked if case == "masked" else args.fixtures / "example_3chr"
        command = [args.java, "-jar", args.jar, "regenie-tools", "--method", "bt-java", "--genotypes", source,
                   "--phenotypes", args.fixtures / "phenotype_bin.txt", "--phenotype-columns", "Y1",
                   "--covariates", args.fixtures / "covariates.txt", "--covariate-columns", "V1,V2,V3",
                   "--loco", controls / "binary.loco", "--allele-order", order, "--min-mac", str(mac),
                   "--out", dest, "--no-config", "--no-log"]
        threshold = {"p126": .999, "rare": .5}.get(case, .05)
        if mode != "none":
            command.extend(["--correction", mode, "--p-threshold", str(threshold), "--firth-se", str(back).lower()])
            if mode == "firth-approx" and version == "4.1.3":
                command.extend(["--approx-carriers", "true"])
        p = subprocess.run(command, timeout=150, capture_output=True, text=True, errors="replace")
        if p.returncode == 3:
            raise FileNotFoundError(f"Inspect {dest}/WARNINGS.md")
        require(p.returncode == 0, f"{version} {case} Java exit {p.returncode}. {p.stderr[-400:]}")
        status = json.loads((dest / "analysis-status.json").read_bytes())
        require(status["exit_code"] == 0 and (dest / "WARNINGS.md").is_file(), f"Inspect {dest}")
        control = controls / (case + ".regenie")
        report = compare(read(control), read(dest / "results.tsv"), scores, case, mode, threshold)
        require(len((dest / "excluded.tsv").read_text().splitlines()) == (11 if case == "masked" else 1),
                f"Check exclusions in {dest}")
        results.append(dict(version=version, case=case, **report, control_sha256=digest(control),
                            loco_sha256=digest(controls / "binary.loco"), output_sha256=digest(dest / "results.tsv")))
    require(rec["outputs"] == {k: digest(controls / k) for k in files}, "Controls changed during comparison")
    return results


def run(args):
    check_inputs(args.fixtures)
    args.out.mkdir(parents=True)
    r = Path(__file__).with_name("check.R")
    files = dict(jar=args.jar, verifier=Path(__file__), reference=r.with_name("reference.py"), r=r, releases=RELEASES)
    hashes = {key + "_sha256": digest(path) for key, path in files.items()}
    results = []
    with tempfile.TemporaryDirectory(dir=args.out) as d:
        mask(args.fixtures, Path(d))
        for version, profile in json.loads(RELEASES.read_bytes()).items():
            results.extend(verify_version(args, version, profile, Path(d) / "masked"))
    numerical = subprocess.check_output([args.rscript, "--vanilla", r, args.fixtures,
                                         args.controls / "4.1.3/binary.loco", args.out], text=True, timeout=180)
    require("carriers[4]" in numerical, "Review R numerical checks")
    check_inputs(args.fixtures)
    require(hashes == {key + "_sha256": digest(path) for key, path in files.items()}, "Inputs changed")
    total = sum(x["rows"] for x in results)
    corrected = sum(x["corrected"] for x in results)
    report = dict(**hashes, total_rows=total, corrected=corrected, r_check=numerical.strip(), results=results)
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {total} ordered results, {corrected} Firth corrections across {len(results)} cases")
    print(numerical.strip())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("--controls", "--jar", "--out"):
        parser.add_argument(option, type=Path, required=True)
    parser.add_argument("--fixtures", type=Path, default=FIXTURES)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    try:
        run(args)
    except (FileNotFoundError, PermissionError) as e:
        print("SKIP3", e, "Check Java, Rscript, the inputs, controls and local permissions.", file=sys.stderr)
        return 3
    except Exception as e:
        print("FAIL2", e, "Inspect the indicated run and retry with a new --out.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
