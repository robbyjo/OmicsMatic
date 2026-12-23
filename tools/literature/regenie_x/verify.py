#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit sex-aware single-variant REGENIE tests, control provenance and published X regions."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

from pypdf import PdfReader
from independent import check_binary
from reference import RELEASES, cases, commands, fixture, sha
from studies import check_studies

SOURCES = {
    "R047.xlsx": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM4_ESM.xlsx",
        "4f4378c1839bcde87b58fa3d1ebd95f60bdcfa36d8cb8de14fc58a33ae4892ad"
    ],
    "R047.docx": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx",
        "6321a014eb442239930e6ccc830256e4cf351950671a9c5f0c484a9b286d4b13"
    ],
    "P074.xlsx": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/41588_2025_2417_MOESM4_ESM.xlsx",
        "af83d684706414faa7d86f00a6be42d4d742693a239caa7454845c8de2477e46"
    ],
    "P074.pdf": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/41588_2025_2417_MOESM1_ESM.pdf",
        "78b133a949b963d8c1fb57dd1a7a27c879d93dfaecb76fb7c1a002df76068961"
    ],
    "P074.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/PMC12807872.1.xml",
        "b6df843a644e0ce7341601dbb3dad54f840fffe0e23388ed0eddf0dfebffc09b"
    ],
    "R047.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/PMC12443626.1.xml",
        "172605c82458a985adda4641543cef493468794378f9c8d41a395a856b1ab175"
    ],
    "R051.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/PMC12256796.1.xml",
        "5968498f6482b60002fcaa7fd65a4b2ccca894eb091afde15841ad88cd0529b0"
    ]
}
FIELDS = ("A1FREQ", "BETA", "SE", "CHISQ", "LOG10P")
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
    args = ["regenie-tools", "--method", trait.lower() + "-java", "--genotypes", data / "example",
            "--phenotype-columns", trait, "--phenotypes", data / "phenotypes.txt",
            "--covariates", data / "covar.txt", "--covariate-columns", "AGE",
            "--loco", data / (trait + ".loco"), "--genome-build", case["build"],
            "--x-profile", version, "--allele-order", case["order"], "--min-mac", str(case["mac"]),
            "--out", dest, "--no-config", "--no-log"]
    if case["stratum"] != "combined":
        args += ["--sex-specific", case["stratum"]]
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
    require(columns == "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA".split(),
            f"Unexpected reference fields in {file}")
    return [dict(zip(columns, row.split(), strict=True)) for row in lines[1:]]


def check_run(version, case, data, directory, control, record, writer):
    name = case["name"]
    rows = table(directory / "results.tsv")
    excluded = table(directory / "excluded.tsv")
    audit = table(directory / "x-variants.tsv")
    original = reference_rows(version, case, control, record)
    require(len(rows) == len(original) and len(rows) + len(excluded) == 21, f"Check {version} {name} size")
    require({v["ID"] for v in rows + excluded} == {f"r{i}" for i in range(21)}, "Check marker population")
    require([v["ID"] for v in audit] == [f"r{i}" for i in range(1, 21)], "Check X audit")
    require(all(v["REASON"] in ("LOW_MAC", "MONOMORPHIC") for v in excluded), "Unexpected exclusion")
    deltas = collections.Counter()
    largest = dict.fromkeys(FIELDS, 0.)
    expected = {}
    if case["correction"] != "none":
        baseline = control / "BT-combined.regenie"
        expected = {v.split()[2]: float(v.split()[11]) > -math.log10(.5)
                    for v in baseline.read_text().splitlines()[1:]}
    changed = 0
    for native, upstream in zip(rows, original, strict=True):
        marker = native["ID"]
        context = f"{version} {name} {marker}"
        require(all(native[k] == upstream[k] for k in KEYS), "Marker identity, N or test differs " + context)
        correction = native.get("CORRECTION", "SCORE")
        if correction != "SCORE":
            changed += 1
        require(correction == (case["correction"].upper().replace("-", "_")
                               if expected.get(marker, False) else "SCORE"), "Correction differs " + context)
        for field in FIELDS:
            x, y = float(upstream[field]), float(native[field])
            require(math.isfinite(x) and math.isfinite(y), "Nonfinite result " + context)
            # The established binary verifier's six-significant-digit allowance.
            limit = 2e-8 + (.51 * 10**(math.floor(math.log10(abs(x))) - 5) if x else 0.)
            delta = abs(x-y)
            largest[field] = max(largest[field], delta)
            if delta > limit:
                writer.writerow([version, name, marker, correction, field, x, y, delta, limit])
                deltas[field] += 1
                # Preserve these differences. Require independent checks of every binary fit.
                require(field != "A1FREQ" and version == "4.1.3" and case["trait"] == "BT",
                        "Unexpected difference " + context + " " + field)
    independent = check_binary(data, directory, version, case) if case["trait"] == "BT" else None
    if independent is not None:
        require(independent["check_count"] == len(rows) and independent["corrected"] == changed,
                "Incomplete independent checks for " + name)
    return dict(rows=len(rows), excluded=len(excluded), corrected=changed, x_rows=sum(v["CHROM"] == "23" for v in rows),
                beyond_print=dict(deltas), maximum_absolute=largest, independent=independent)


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
        writer.writerow(["version", "case", "variant", "method", "field", "upstream", "java", "absolute", "allowance"])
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
    require(len(tested) == 46, "Incomplete control run matrix")
    aggregate = {key: sum(v[key] for v in tested) for key in ("rows", "x_rows", "excluded", "corrected")}
    require(aggregate == dict(rows=892, x_rows=846, excluded=74, corrected=22), "Check admission totals")
    beyond = sum((collections.Counter(v["beyond_print"]) for v in tested), collections.Counter())
    if beyond:
        print("WARNING. Some binary statistics differ from REGENIE 4.1.3 beyond the printing allowance.",
              "See differences.tsv and independent checks.", file=sys.stderr)
    check = args.out / "studies"
    check.mkdir()
    audit = check_studies(args.inputs, check, args.java, args.jar)
    pdf = PdfReader(args.inputs / "P074.pdf")
    for page in (5, 7, 18, 19):
        text = " ".join(pdf.pages[page-1].extract_text().split()).lower()
        require("regenie" in text and "logistic regression" in text and "sex" in text,
                f"Review P074 supplement, page {page}")
    require(digest(args.jar) == jar_hash and all(digest(args.inputs / n) == v[1] for n, v in SOURCES.items()),
            "Changed inputs or package")
    report = dict(jar_sha256=jar_hash, reference_sha256=digest(Path(__file__).with_name("reference.py")),
                  control_pins_sha256=digest(RELEASES), runtime_outputs=controls, synthetic_inputs=inputs,
                  tests=results, runs=len(tested), totals=aggregate, beyond_print=dict(beyond),
                  max_abs={field: max(v["maximum_absolute"][field] for v in tested) for field in FIELDS},
                  binary_rows=sum(v["rows"] for v in tested if v["independent"]),
                  independent_max_abs=max(v["independent"]["max_abs"] for v in tested if v["independent"]),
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
