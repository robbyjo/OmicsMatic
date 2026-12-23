#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify additive dosage analyses against REGENIE, independent fits and published allele definitions."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import xml.etree.ElementTree as ET
from independent import check_case, _predict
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
    "R047.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/PMC12443626.1.xml",
        "172605c82458a985adda4641543cef493468794378f9c8d41a395a856b1ab175"
    ],
    "P107.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/PMC13649558.1.xml",
        "3fce222355b45db856e7ebd5e604983d46ad4edbd1a923a3da3853172f10a73f"
    ],
    "P168.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/PMC13447103.1.xml",
        "58370632a5383a7b5d8e9a2598ccff1249cbcac2a40f86f2a62afe653989d5d3"
    ],
    "P186.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11639076.1/PMC11639076.1.xml",
        "b2bcf356957db1d575ca509294a90c18d5602f47d011deeb58ae2c371709f651"
    ],
    "P216.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/PMC12696490.1.xml",
        "fc89a9120bdc97bd281ece0cbfab3e335fb6f0098bbc386fbb4b8ce7ce982b6f"
    ],
    "P250.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/PMC11390475.1.xml",
        "eb9935faa515e738af21fb78f2131f9be0ded5b408354b2cd9481a7d55e08a2a"
    ],
    "R010.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12513840.1/PMC12513840.1.xml",
        "15343d460d007d7a302fee280899556befdf63fc90548195fcf18a99ea5336a9"
    ],
    "R038.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/PMC12851931.1.xml",
        "0dd1c7f36bf36c0050b32ae3ee93d2e370b65f7f577503ceca74f7c1360aa96a"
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
    args = ["regenie-tools", "--method", trait.lower() + "-java", "--genotypes", data / ("example16.bgen" if case["bits"] == 16 else "example.bgen"),
            "--format", "bgen", "--sample", data / "example.sample",
            "--phenotype-columns", trait, "--phenotypes", data / "phenotypes.txt",
            "--covariates", data / "covar.txt", "--covariate-columns", "AGE",
            "--loco", data / (trait + ".loco"), "--genome-build", case["build"],
            "--x-profile", version, "--allele-order", case["order"], "--min-mac", str(case["mac"]),
            "--out", dest, "--no-config", "--no-log"]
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
    require(columns == "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA".split(),
            f"Unexpected reference fields in {file}")
    return [dict(zip(columns, row.split(), strict=True)) for row in lines[1:]]


def roundoff(x):
    return 2e-8 + (.51 * 10**(math.floor(math.log10(abs(x))) - 5) if x else 0.)


def legacy_panel(folder):
    """Synthetic diagnostic only. Recreate v2.2.4's Oxford header flags without moving any IDs."""
    fixture(folder)
    sample = folder / "example.sample"
    lines = sample.read_text().splitlines()
    rows = [line.split() for line in lines[2:]]
    require(len(rows) == 600, "Use only the generated comparison panel")
    # Geno.cpp v2.2.4 appended the two nonmale header fields before reading sample sex.
    flags = ["2", "2"] + [row[3] for row in rows[:-2]]
    require([i for i, row in enumerate(rows) if row[3] != flags[i]] == [0], "Changed diagnostic panel")
    sample.write_bytes(("\n".join(lines[:2] + [" ".join(row[:3] + [s]) for row, s in zip(rows, flags, strict=True)])
                        + "\n").encode())


def check_run(version, case, data, directory, control, record, writer, legacy):
    name = case["name"]
    rows = table(directory / "results.tsv")
    excluded = table(directory / "excluded.tsv")
    audit = table(directory / "dosages.tsv")
    original = reference_rows(version, case, control, record)
    require(len(rows) == len(original) and len(rows) + len(excluded) == 24, f"Check {version} {name} size")
    require({v["ID"] for v in rows + excluded} == {f"r{i}" for i in range(24)}, "Check marker population")
    require([v["ID"] for v in audit] == [f"r{i}" for i in range(24)], "Check dosage audit")
    require(all(v["REASON"] in ("LOW_MAC", "LOW_INFO") for v in excluded), "Unexpected exclusion")
    deltas = collections.Counter()
    header_effects = collections.Counter()
    largest = dict.fromkeys(FIELDS, 0.)
    expected = {}
    if case["correction"] != "none":
        baseline = control / "BT-combined.regenie"
        expected = {v.split()[2]: float(v.split()[12]) > -math.log10(.5)
                    for v in baseline.read_text().splitlines()[1:]}
    changed = shifted = 0
    old = None
    if version == "2.2.4":
        old = _predict(legacy, version, case)[0]["results.tsv"]
        require(len(old) == len(rows), "Check 2.2.4 header diagnostic")
        require("Oxford header" in (directory / "WARNINGS.md").read_text(), "Missing 2.2.4 warning")
    for i, (native, upstream) in enumerate(zip(rows, original, strict=True)):
        marker = native["ID"]
        context = f"{version} {name} {marker}"
        require(all(native[k] == upstream[k] for k in KEYS if k != "N"), "Marker identity or test differs " + context)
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
        sex_change = old is not None and case["stratum"] != "combined"
        offset = int(native["N"]) - int(upstream["N"])
        require(offset == ({"male": 1, "female": -1}[case["stratum"]] if sex_change else 0),
                "Unexpected sample size " + context)
        if sex_change:
            shifted += 1
            writer.writerow([version, name, marker, correction, "N", upstream["N"], native["N"],
                             abs(offset), 0, "OXFORD_HEADERS"])
            header_effects["N"] += 1
        for field in FIELDS:
            if "NA" in (upstream[field], native[field]):
                require(field == "INFO" and native[field] == upstream[field], "Unexpected NA " + context)
                continue
            x, y = float(upstream[field]), float(native[field])
            require(math.isfinite(x) and math.isfinite(y), "Nonfinite result " + context)
            limit = roundoff(x)
            delta = abs(x - y)
            if not sex_change:
                largest[field] = max(largest[field], delta)
            if delta > limit:
                writer.writerow([version, name, marker, correction, field, x, y, delta, limit,
                                 "OXFORD_HEADERS" if sex_change else "NUMERICAL"])
                if sex_change:
                    header_effects[field] += 1
                else:
                    deltas[field] += 1
                    require(field not in ("A1FREQ", "INFO") and version == "4.1.3" and case["trait"] == "BT",
                            "Unexpected difference " + context + " " + field)
    independent = check_case(data, directory, version, case)
    require(independent["rows"] == len(rows) and independent["corrected"] == changed,
            "Incomplete independent checks for " + name)
    return dict(rows=len(rows), excluded=len(excluded), corrected=changed, x_rows=sum(v["CHROM"] == "23" for v in rows),
                beyond_print=dict(deltas), maximum_absolute=largest, independent=independent, trait=case["trait"],
                header_rows=shifted, header_effects=dict(header_effects), legacy_replay=len(old) if old else 0,
                masked_info=sum(v["INFO"] == "NA" for v in rows))


def methods(folder):
    """Verify the relevant text in each pinned article. These anchors do not establish file formats."""
    anchors = {
        "P107": (42, "dosages were used", "Firth"),
        "P168": (54, "v.4.0", "imputed and sequenced"),
        "P186": (14, "v.2.2.4", "imputed genotypes"),
        "P216": (35, "ridge regression", "9,607,831 imputed variants"),
        "P250": (78, "INFO score > 0.7", "minimum MAC of 400", "approximate Firth"),
        "R038": (67, "dosage genotypes", "34 quantitative and binary phenotypes"),
        "R010": (45, "v3.2.5", "imputed genetic data")
    }
    for name, (i, *words) in anchors.items():
        paragraphs = ET.parse(folder / (name + ".xml")).findall(".//body//p")
        text = " ".join("".join(paragraphs[i-1].itertext()).split())
        require("regenie" in text.lower() and all(word in text for word in words), f"Check {name} paragraph {i}")
    return {k: v[0] for k, v in anchors.items()}


def execute(args):
    pins = json.loads(RELEASES.read_bytes())
    jar_hash = digest(args.jar)
    for name, (url, checksum) in SOURCES.items():
        require(digest(args.inputs / name) == checksum, f"Restore {name} from {url}")
    args.out.mkdir(parents=True)
    data = args.out / "synthetic"
    fixture(data)
    legacy = args.out / "header-diagnostic"
    legacy_panel(legacy)
    anchors = methods(args.inputs)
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
                results[version][case["name"]] = check_run(version, case, data, dest, control, record, writer, legacy)
    tested = [v for group in results.values() for v in group.values()]
    require(len(tested) == 68, "Incomplete control run matrix")
    aggregate = {key: sum(v[key] for v in tested) for key in ("rows", "x_rows", "excluded", "corrected")}
    require(aggregate == dict(rows=1448, x_rows=756, excluded=184, corrected=20), "Check admission totals")
    header_rows = sum(v["header_rows"] for v in tested)
    header_fields = sum((collections.Counter(v["header_effects"]) for v in tested), collections.Counter())
    replayed = sum(v["legacy_replay"] for v in tested)
    require((header_rows, replayed, sum(header_fields.values())) == (88, 252, 592),
            "Changed 2.2.4 header comparison")
    print("WARNING. REGENIE 2.2.4 Oxford header handling changes 88 synthetic associations.",
          "Keep true sample sex aligned with IDs.", file=sys.stderr)
    beyond = sum((collections.Counter(v["beyond_print"]) for v in tested), collections.Counter())
    if beyond:
        print("WARNING. Some binary statistics differ from REGENIE 4.1.3 beyond the printing allowance.",
              "See differences.tsv and independent checks.", file=sys.stderr)
    check = args.out / "studies"
    check.mkdir()
    audit = check_studies(args.inputs, check, args.java, args.jar)
    require(audit["rows"] == 28674 and audit["artificial_dosages"], "Missing study allele checks")
    require(digest(args.jar) == jar_hash and all(digest(args.inputs / n) == v[1] for n, v in SOURCES.items()),
            "Changed inputs or package")
    report = dict(jar_sha256=jar_hash, reference_sha256=digest(Path(__file__).with_name("reference.py")),
                  control_pins_sha256=digest(RELEASES), runtime_outputs=controls, synthetic_inputs=inputs,
                  tests=results, runs=len(tested), totals=aggregate, beyond_print=dict(beyond),
                  max_abs={field: max(v["maximum_absolute"][field] for v in tested) for field in FIELDS},
                  binary_rows=sum(v["rows"] for v in tested if v["trait"] == "BT"),
                  independent_max_abs=max(v["independent"]["max_abs"] for v in tested if v["independent"]),
                  masked_info=sum(v["masked_info"] for v in tested), header_rows=header_rows,
                  header_fields=dict(header_fields), legacy_replayed=replayed, body_paragraphs=anchors,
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
