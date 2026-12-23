#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify dominant and recessive tests against REGENIE, independent fits and published allele definitions."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

from independent import check_case, _predict
from reference import RELEASES, cases, commands, fixture
from studies import check_studies

SOURCES = {
    "P186.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11639076.1/PMC11639076.1.xml",
        "b2bcf356957db1d575ca509294a90c18d5602f47d011deeb58ae2c371709f651"
    ],
    "P186.pdf": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11639076.1/mmc1.pdf",
        "a348189ad25617ff0d3f96516a3af2014158f24641721b9fd906a1bad9f2d4b1"
    ]
}
FIELDS = ("A1FREQ", "INFO", "BETA", "SE", "CHISQ", "LOG10P")
KEYS = ("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "N", "TEST")


def require(ok, text):
    if not ok:
        raise ValueError(text)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def params(version, case, data, dest):
    trait = case["trait"]
    args = ["regenie-tools", "--method", trait.lower() + "-java", "--test", case["test"],
            "--phenotype-columns", trait, "--phenotypes", data / "phenotypes.txt",
            "--covariates", data / "covar.txt", "--covariate-columns", "AGE",
            "--loco", data / (trait + ".loco"), "--genome-build", case["build"],
            "--x-profile", version, "--allele-order", case["order"], "--min-mac", str(case["mac"]),
            "--out", dest, "--no-config", "--no-log"]
    if case["format"] == "bgen":
        name = "missing.bgen" if case["missing"] else "example16.bgen" if case["bits"] == 16 else "example.bgen"
        args += ["--format", "bgen", "--sample", data / "example.sample", "--genotypes", data / name]
    else:
        args += ["--genotypes", data / "example"]
    if case["min_homs"] is not None:
        args += ["--min-homs", str(case["min_homs"])]
    if case["stratum"] != "combined":
        args += ["--sex-specific", case["stratum"]]
    if case["info"] is not None:
        args += ["--min-info", str(case["info"])]
    if case["skip"]:
        args += ["--skip-dosage-comp", "true"]
    if case["correction"] != "none":
        args += ["--correction", case["correction"], "--p-threshold", "0.5"]
        if case["correction"] == "firth-approx":
            args += ["--approx-carriers", "true"]
    return args



def reference_rows(version, case, directory, record):
    name = case["name"]
    file = directory / (name + ".regenie")
    entry = record["runs"][name]
    require(entry["argv"] == commands(version, case) and entry["sha256"] == digest(file),
            f"Check reference command and file {file}")
    lines = file.read_text().splitlines()
    columns = lines[0].split()
    expected = "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA".split()
    if case["format"] == "bgen":
        expected.insert(6, "INFO")
    require(columns == expected,
            f"Unexpected reference fields in {file}")
    return [dict(zip(columns, row.split(), strict=True)) for row in lines[1:]]


def roundoff(x):
    return 2e-8 + (.51 * 10**(math.floor(math.log10(abs(x))) - 5) if x else 0.)


def check_run(version, case, data, directory, control, record, writer):
    name = case["name"]
    rows = table(directory / "results.tsv")
    excluded = table(directory / "excluded.tsv")
    audit = table(directory / "inheritance.tsv")
    fields = [k for k in FIELDS if case["format"] == "bgen" or k != "INFO"]
    original = reference_rows(version, case, control, record)
    require(len(rows) == len(original) and len(rows) + len(excluded) == 24, f"Check {version} {name} size")
    require({v["ID"] for v in rows + excluded} == {f"r{i}" for i in range(24)}, "Check marker population")
    require([v["ID"] for v in audit] == [f"r{i}" for i in range(24)], "Check inheritance audit")
    require(all(v["REASON"] == "LOW_HOMS" for v in excluded), "Unexpected exclusion")
    deltas = collections.Counter()
    shifted_fields = collections.Counter()
    largest = dict.fromkeys(FIELDS, 0.)
    expected = {}
    if case["correction"] != "none":
        baseline = control / (name.split("-firth")[0] + ".regenie")
        expected = {v.split()[2]: float(v.split()[-2]) > -math.log10(.5)
                    for v in baseline.read_text().splitlines()[1:]}
    changed = shifted = 0
    old = None
    failures = []
    if version == "2.2.4" and case["format"] == "bgen":
        old = _predict(data, version, case, legacy=True)[0]["results.tsv"]
        require(len(old) == len(rows), "Check 2.2.4 diagnostic")
        require("Oxford header" in (directory / "WARNINGS.md").read_text(), "Missing 2.2.4 warning")
    for i, (native, upstream) in enumerate(zip(rows, original, strict=True)):
        marker = native["ID"]
        context = f"{version} {name} {marker}"
        require(all(native[k] == upstream[k] for k in KEYS), "Marker identity or test differs " + context)
        correction = native.get("CORRECTION", "SCORE")
        if correction != "SCORE":
            changed += 1
        require(correction == (case["correction"].upper().replace("-", "_")
                               if expected.get(marker, False) else "SCORE"), "Correction differs " + context)
        if old is not None:
            require(all(str(old[i][k]) == upstream[k] for k in KEYS), "Legacy diagnostic identity " + context)
            for field in FIELDS:
                x = float(upstream[field])
                require(abs(x - float(old[i][field])) <= roundoff(x), "Legacy diagnostic " + context + field)
        failed = upstream["EXTRA"] == "TEST_FAIL"
        if failed:
            require(correction == "FIRTH_APPROX" and upstream["CHISQ"] == upstream["LOG10P"] == "NA"
                    and "VERIFY SPARSE FITS" in (directory / "WARNINGS.md").read_text(),
                    "Check failure status " + context)
            failures.append(marker)
        else:
            require(upstream["EXTRA"] == "NA", "Unexpected original status " + context)
        legacy_missing = old is not None and case["missing"] and marker == "r0"
        if legacy_missing:
            require("Missing 8-bit BGEN" in (directory / "WARNINGS.md").read_text(), "Missing alignment warning")
            shifted += 1
        for field in fields:
            if failed and field in ("BETA", "SE", "CHISQ", "LOG10P"):
                writer.writerow([version, name, marker, correction, field, upstream[field], native[field],
                                 "NA", "NA", "TEST_FAIL"])
                continue
            if "NA" in (upstream[field], native[field]):
                require(field == "INFO" and native[field] == upstream[field], "Unexpected NA " + context)
                continue
            x, y = float(upstream[field]), float(native[field])
            require(math.isfinite(x) and math.isfinite(y), "Nonfinite result " + context)
            limit = roundoff(x)
            delta = abs(x - y)
            if not legacy_missing:
                largest[field] = max(largest[field], delta)
            if delta > limit:
                writer.writerow([version, name, marker, correction, field, x, y, delta, limit,
                                 "MISSING_8BIT" if legacy_missing else "NUMERICAL"])
                if legacy_missing:
                    shifted_fields[field] += 1
                else:
                    deltas[field] += 1
                    require(field not in ("A1FREQ", "INFO") and version == "4.1.3" and case["trait"] == "BT"
                            and correction.startswith("FIRTH") and delta < .0005,
                            "Unexpected difference " + context + " " + field)
    independent = check_case(data, directory, version, case)
    require(independent["rows"] == len(rows) and independent["corrected"] == changed,
            "Incomplete independent checks for " + name)
    return dict(rows=len(rows), excluded=len(excluded), corrected=changed, x_rows=sum(v["CHROM"] == "23" for v in rows),
                beyond_print=dict(deltas), maximum_absolute=largest, independent=independent, trait=case["trait"],
                shifted_rows=shifted, shifted_fields=dict(shifted_fields), legacy_replay=len(old) if old else 0,
                failed_upstream=failures, masked_info=sum(v.get("INFO") == "NA" for v in rows))


def execute(args):
    pins = json.loads(RELEASES.read_bytes())
    jar_hash = digest(args.jar)
    for name, (url, checksum) in SOURCES.items():
        require(digest(args.inputs / name) == checksum, f"Restore {name} from {url}")
    args.out.mkdir(parents=True)
    data = args.out / "synthetic"
    fixture(data)
    inputs = {p.name: digest(p) for p in data.iterdir()}
    results, controls = {}, {}
    with (args.out / "differences.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["version", "case", "variant", "method", "field", "upstream", "java", "absolute", "allowance", "cause"])
        for version, info in pins.items():
            folder = args.out / version
            folder.mkdir()
            control = args.controls / version
            record = json.loads((control / "provenance.json").read_bytes())
            require(record["version"] == version and record["sha256"] == info["linux"]["executable_sha256"]
                    and inputs == record["inputs"], "Check synthetic data or runtime " + version)
            controls[version] = {name: v["sha256"] for name, v in record["runs"].items()}
            results[version] = {}
            for case in cases(version):
                dest = folder / case["name"]
                command = [args.java, "-jar", args.jar, *params(version, case, data, dest)]
                run = subprocess.run(command, capture_output=True, timeout=90)
                if run.returncode:
                    raise RuntimeError(f"{version} {case['name']} {run.stderr[-500:]}")
                require(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == 0,
                        f"Check native status {dest}")
                results[version][case["name"]] = check_run(version, case, data, dest, control, record, writer)
    tested = [v for group in results.values() for v in group.values()]
    require(len(tested) == 100, "Incomplete control run matrix")
    aggregate = {key: sum(v[key] for v in tested) for key in ("rows", "x_rows", "excluded", "corrected")}
    require(aggregate == dict(rows=2362, x_rows=1200, excluded=38, corrected=114), "Check admission totals")
    shifted_rows = sum(v["shifted_rows"] for v in tested)
    shifted_fields = sum((collections.Counter(v["shifted_fields"]) for v in tested), collections.Counter())
    replayed = sum(v["legacy_replay"] for v in tested)
    require((shifted_rows, replayed, sum(shifted_fields.values())) == (4, 288, 16),
            "Changed 2.2.4 indexing comparison")
    failures = {v + "/" + k: r["failed_upstream"] for v, group in results.items()
                for k, r in group.items() if r["failed_upstream"]}
    require(failures == {"4.1.3/BT-bed-dominant-firth-approx": ["r5"]}, "Changed upstream failure")
    print("WARNING. REGENIE 2.2.4 shifts missing 8-bit BGEN data in four tests. Preserve sample alignment.",
          "Release 4.1.3 reports TEST_FAIL on dominant BED r5 under approximate Firth. Review differences.tsv.",
          file=sys.stderr)
    beyond = sum((collections.Counter(v["beyond_print"]) for v in tested), collections.Counter())
    if beyond:
        print("WARNING. Some binary statistics differ from REGENIE 4.1.3 beyond the printing allowance.",
              "See differences.tsv and independent checks.", file=sys.stderr)
    check = args.out / "studies"
    check.mkdir()
    audit = check_studies(args.inputs, check, args.java, args.jar)
    require(audit["rows"] == 7 and audit["synthetic_admitted"] == 28 and audit["synthetic_low_homs"] == 4, "Missing study allele checks")
    require(digest(args.jar) == jar_hash and all(digest(args.inputs / n) == v[1] for n, v in SOURCES.items()),
            "Changed inputs or package")
    report = dict(jar_sha256=jar_hash, reference_sha256=digest(Path(__file__).with_name("reference.py")),
                  control_pins_sha256=digest(RELEASES), runtime_outputs=controls, synthetic_inputs=inputs,
                  tests=results, runs=len(tested), totals=aggregate, beyond_print=dict(beyond),
                  max_abs={field: max(v["maximum_absolute"][field] for v in tested) for field in FIELDS},
                  binary_rows=sum(v["rows"] for v in tested if v["trait"] == "BT"),
                  independent_max_abs=max(v["independent"]["max_abs"] for v in tested if v["independent"]),
                  masked_info=sum(v["masked_info"] for v in tested), shifted_rows=shifted_rows,
                  shifted_fields=dict(shifted_fields), legacy_replayed=replayed, upstream_failures=failures,
                  imputed=sum(v["independent"]["imputed"] for v in tested),
                  differences_sha256=digest(args.out / "differences.tsv"), studies=audit,
                  study_audit_sha256=digest(check / "study-audit.tsv"))
    (args.out / "checked.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(aggregate, dict(beyond), report["independent_max_abs"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "out", "controls", "inputs"):
        parser.add_argument("--" + key, type=Path, required=True)
    execute(parser.parse_args())


if __name__ == "__main__":
    main()
