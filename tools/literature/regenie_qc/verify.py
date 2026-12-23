#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check imputed-panel decisions and native association with original runs and independent fits."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import zlib

from independent import check_panel, check_fit
from reference import RELEASES, VERSION, PROFILES, N, cases, commands, expected, fixture, qc_args
from studies import check_studies

SOURCES = {
    "P250.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/PMC11390475.1.xml",
        "eb9935faa515e738af21fb78f2131f9be0ded5b408354b2cd9481a7d55e08a2a"
    ],
    "R038.xml": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/PMC12851931.1.xml",
        "0dd1c7f36bf36c0050b32ae3ee93d2e370b65f7f577503ceca74f7c1360aa96a"
    ],
    "P250.xlsx": [
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/41588_2024_1898_MOESM4_ESM.xlsx",
        "bb33c6227e3a7766682496d0343ba324932db479b0a140ac844a02bb3d704b52"
    ]
}
FIELDS = ("A1FREQ", "INFO", "BETA", "SE", "CHISQ", "LOG10P")


def require(ok, text):
    if not ok:
        raise ValueError(text)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def params(case, panel):
    trait = case["trait"]
    args = ["regenie-tools", "--method", trait.lower() + "-java", "--format", "bgen",
            "--genotypes", f"chr{case['shard']}.bgen", "--sample", "example.sample",
            "--panel-qc", str(panel), "--phenotypes", "phenotypes.txt", "--phenotype-columns", trait,
            "--covariates", "covar.txt", "--covariate-columns", "AGE", "--loco", trait + ".loco",
            "--allele-order", case["order"], "--min-mac", str(case["mac"])]
    if case["correction"] == "firth-approx":
        args += ["--correction", "firth-approx", "--p-threshold", "0.5", "--approx-carriers", "true"]
    return args


def run(args, data, command, dest):
    call = [args.java, "-jar", args.jar, *command, "--out", dest, "--no-config", "--no-log"]
    proc = subprocess.run(call, cwd=data, capture_output=True, timeout=120)
    if proc.returncode:
        raise RuntimeError(f"Check {dest}, exit {proc.returncode} {proc.stderr[-600:]}")
    require(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == 0, "Check native status")


def check_run(case, data, panel, dest, controls, record, writer):
    name = case["name"]
    output = controls / (name + ".regenie")
    receipt = record["runs"][name]
    require(receipt["argv"] == commands(VERSION, case) and receipt["sha256"] == digest(output),
            "Unexpected control input or output " + name)
    lines = output.read_text().splitlines()
    keys = lines[0].split()
    require(keys == "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA".split(),
            "Changed original columns " + name)
    original = [dict(zip(keys, line.split(), strict=True)) for line in lines[1:]]
    plan = expected(case["profile"])
    require([row["ID"] for row in original] == plan["admitted"][case["shard"]], "Check original admission " + name)
    rows = table(dest / "results.tsv")
    selection = table(dest / "panel-selection.tsv")
    doses = table(dest / "dosages.tsv")
    inputs = [v for v in table(panel / "variants.tsv") if v["chrom"] == str(case["shard"])]
    require(len(selection) == len(doses) == len(inputs) == 20, "Missing selection rows " + name)
    for src, audit, dose in zip(inputs, selection, doses, strict=True):
        key = src[case["id_field"]]
        require(audit["ID"] == dose["ID"] == key and audit["TRAIT_N"] == dose["N_OBSERVED"]
                and float(audit["TRAIT_MAC"]) == float(dose["MAC"]) and audit["TRAIT_INFO"] == dose["INFO"],
                "Mismatched trait audit " + name + " " + key)
        for a, b in [("CHROM", "chrom"), ("GENPOS", "position"), ("SNPID", "snpid"), ("RSID", "rsid"),
                     ("PANEL_INFO", "info"), ("PANEL_MAF", "panel_maf"), ("QC_DOSAGE_MAF", "dosage_maf"),
                     ("PANEL_DECISION", "decision")]:
            require(audit[a] == src[b], "Changed panel field " + name + " " + key + " " + a)
    require(len(rows) == len(original), "Check association count " + name)
    counts = collections.Counter()
    maximum = dict.fromkeys(FIELDS, 0.)
    for made, target in zip(rows, original, strict=True):
        marker = target["ID"]
        key = marker if case["id_field"] == "rsid" else plan["names"][marker]
        require(made["ID"] == key and target["EXTRA"] == "NA", "Check marker key or failure " + name)
        require(all(made[k] == target[k] for k in ("CHROM", "GENPOS", "ALLELE0", "ALLELE1", "N", "TEST")),
                "Unexpected allele, sample count or test " + name + " " + key)
        for field in FIELDS:
            x, y = float(target[field]), float(made[field])
            require(math.isfinite(x) and math.isfinite(y), "Invalid statistic " + name)
            error = abs(y - x)
            allowance = 2e-8 + (.51 * 10**(math.floor(math.log10(abs(x))) - 5) if x else 0.)
            maximum[field] = max(maximum[field], error)
            if error > allowance:
                writer.writerow([name, marker, key, made.get("CORRECTION", "SCORE"), field, x, y, error, allowance])
                counts[field] += 1
                require(field not in ("A1FREQ", "INFO") and error < 2.4e-5, "Unexpected discrepancy " + name)
    checked = check_fit(data, dest, case)
    require(checked["rows"] == len(rows) and checked["excluded"] == 20 - len(rows),
            "Incomplete independent fit " + name)
    return dict(checked, trait=case["trait"], maximum_absolute=maximum, beyond_print=dict(counts))


def text_field(value, length=2):
    raw = value.encode("ascii")
    return len(raw).to_bytes(length, "little") + raw


def study_panel(args, data, studies):
    """Use published autosomal identifiers and INFO, with deliberately artificial calls and outcomes."""
    records = {}
    for row in table(studies / "study-variants.tsv"):
        definition = tuple(row[k] for k in ("CHROM", "GENPOS", "ALLELE0", "ALLELE1", "INFO"))
        require(records.setdefault(row["ID"], definition) == definition, "Conflicting marker " + row["ID"])
    chromosomes = collections.defaultdict(list)
    for marker, (chrom, pos, ref, alt, info) in sorted(records.items()):
        if chrom != "23":
            chromosomes[int(chrom)].append((marker, int(pos), ref, alt, info))
    require(len(records) == 545 and set(chromosomes) == set(range(1, 23)), "Incomplete P250 panel")
    folder = studies / "panel"
    folder.mkdir()
    manifest = ["chrom\tbgen\tmfi"]
    for chrom, variants in sorted(chromosomes.items()):
        mfi = []
        bgen = bytearray(struct.pack("<IIII4sI", 20, 20, len(variants), N, b"bgen", 9))
        for j, (marker, pos, ref, alt, info) in enumerate(variants):
            snpid = f"artificial_{chrom}_{j}"
            mfi.append(f"{snpid} {marker} {pos} {ref} {alt} NA . {info}")
            bgen += text_field(snpid) + text_field(marker) + text_field(str(chrom)) + struct.pack("<IH", pos, 2)
            bgen += text_field(ref, 4) + text_field(alt, 4)
            # The roster excludes the first and last samples. Cycle 400 single-copy carriers through the rest.
            calls = b"".join(bytes((0, 255)) if (i - 1 + j) % (N-2) < 400 else bytes((255, 0)) for i in range(N))
            raw = struct.pack("<IHBB", N, 2, 2, 2) + bytes([2])*N + bytes([0, 8]) + calls
            blob = zlib.compress(raw)
            bgen += struct.pack("<II", len(blob) + 4, len(raw)) + blob
        (folder / f"chr{chrom}.bgen").write_bytes(bgen)
        (folder / f"chr{chrom}.mfi").write_bytes(("\n".join(mfi) + "\n").encode())
        manifest.append(f"{chrom}\tchr{chrom}.bgen\tchr{chrom}.mfi")
    index = folder / "panels.tsv"
    index.write_bytes(("\n".join(manifest) + "\n").encode())
    qc = folder / "qc"
    command = qc_args("p250-ukb")
    command[command.index("--input") + 1] = index
    run(args, data, command, qc)
    total = 0
    for chrom, variants in sorted(chromosomes.items()):
        case = dict(trait="BT", order="first", mac=400, shard=chrom, correction="firth-approx")
        command = params(case, qc)
        command[command.index("--genotypes") + 1] = folder / f"chr{chrom}.bgen"
        dest = folder / f"chr{chrom}"
        run(args, data, command, dest)
        for row, item, audit in zip(table(dest / "results.tsv"), variants, table(dest / "panel-selection.tsv"), strict=True):
            marker, pos, ref, alt, info = item
            require((row["ID"], row["CHROM"], row["GENPOS"], row["ALLELE0"], row["ALLELE1"])
                    == (marker, str(chrom), str(pos), ref, alt), "Unexpected artificial allele identity")
            require(row["N"] == str(N-2) and audit["PANEL_INFO"] == info and audit["PANEL_DECISION"] == "keep"
                    and float(audit["TRAIT_MAC"]) == 400 and float(row["INFO"]) == 1.,
                    "Check artificial cutoff " + marker)
            total += 1
    return dict(autosomal_probes=total, omitted_x_markers=len(records)-total,
                artificial_cohort=True, observed_study_genotypes=False)


def execute(args):
    pins = json.loads(RELEASES.read_bytes())
    jar_hash = digest(args.jar)
    for name, (url, checksum) in SOURCES.items():
        require(digest(args.inputs / name) == checksum, f"Restore {name} from {url}")
    args.out = args.out.resolve()
    args.jar = args.jar.resolve()
    args.out.mkdir(parents=True)
    data = args.out / "synthetic"
    fixture(data)
    inputs = {p.name: digest(p) for p in data.iterdir()}
    controls = args.controls / VERSION
    record = json.loads((controls / "provenance.json").read_bytes())
    require(record["version"] == VERSION and record["sha256"] == pins[VERSION]["linux"]["executable_sha256"]
            and inputs == record["inputs"], "Check reference release and synthetic sources")
    panels, results = {}, {}
    for profile in PROFILES:
        dest = args.out / profile
        run(args, data, qc_args(profile), dest)
        panels[profile] = check_panel(data, dest, profile)
        for i, r in zip((1, 2), table(dest / "panel-bridge.tsv"), strict=True):
            require(r["bgen_sha256"] == inputs[f"chr{i}.bgen"] and r["mfi_sha256"] == inputs[f"chr{i}.mfi"]
                    and r["sample_sha256"] == inputs["example.sample"] and r["profile"] == profile,
                    "Unbound QC result " + profile)
            for key, file in (("samples", "samples.tsv"), ("variants", "variants.tsv"),
                              ("keep", "keep.tsv"), ("extract", "extract.txt")):
                require(r[key + "_sha256"] == digest(dest / file), "Changed QC table " + file)
    with (args.out / "differences.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["case", "rsid", "key", "method", "field", "upstream", "java", "absolute", "allowance"])
        for case in cases(VERSION):
            panel = args.out / case["profile"]
            dest = args.out / case["name"]
            run(args, data, params(case, panel), dest)
            results[case["name"]] = check_run(case, data, panel, dest, controls, record, writer)
    require(len(results) == 18 and results.keys() == record["runs"].keys(), "Unexpected case matrix")
    tested = list(results.values())
    aggregate = {k: sum(v[k] for v in tested) for k in ("rows", "excluded", "dosages", "corrected", "imputed")}
    require(aggregate == dict(rows=214, excluded=146, dosages=360, corrected=7, imputed=1432), "Check totals")
    beyond = sum((collections.Counter(v["beyond_print"]) for v in tested), collections.Counter())
    if beyond:
        print("WARNING. Some statistics differ from original REGENIE beyond printed precision.",
              "Check differences.tsv and the independent fits.", file=sys.stderr)
    studies = args.out / "studies"
    studies.mkdir()
    audit = check_studies(args.inputs, studies)
    audit.update(study_panel(args, data, studies))
    require(audit["autosomal_probes"] == 532 and audit["omitted_x_markers"] == 13, "Check published marker definitions")
    require(digest(args.jar) == jar_hash and all(digest(args.inputs / k) == v[1] for k, v in SOURCES.items()),
            "Changed package or inputs")
    report = dict(jar_sha256=jar_hash, reference_sha256=digest(Path(__file__).with_name("reference.py")),
                  control_pins_sha256=digest(RELEASES), synthetic_inputs=inputs, panels=panels,
                  runtime_outputs={VERSION: {k: v["sha256"] for k, v in record["runs"].items()}},
                  tests=results, runs=len(tested), totals=aggregate, beyond_print=dict(beyond),
                  max_abs={field: max(v["maximum_absolute"][field] for v in tested) for field in FIELDS},
                  binary_rows=sum(v["rows"] for v in tested if v["trait"] == "BT"),
                  independent_max_abs=max(v["max_abs"] for v in tested),
                  differences_sha256=digest(args.out / "differences.tsv"), studies=audit,
                  study_audit_sha256=digest(studies / "study-audit.tsv"),
                  study_variants_sha256=digest(studies / "study-variants.tsv"))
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
