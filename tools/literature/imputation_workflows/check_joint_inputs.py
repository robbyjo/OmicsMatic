#!/usr/bin/env python3
"""Compare native joint chip input with bcftools and original SHAPEIT4 4.1.3 with its packaged adapter."""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import subprocess


def output(*command):
    return subprocess.check_output([str(x) for x in command], text=True)


def calls(path):
    lines = output("bcftools", "query", "-f", "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n", path).splitlines()
    return [line.split("\t") for line in lines]


def genotypes(row):
    result = []
    for gt in row[4:]:
        alleles = gt.replace("|", "/").split("/")
        result.append("./." if "." in alleles else "/".join(sorted(alleles)))
    return result


def run(args):
    args.out.mkdir(parents=True, exist_ok=False)
    cohorts = ("ASA", "UKB")
    inputs = [args.phase_input / name / "target.vcf.gz" for name in cohorts]
    cohort_list = args.out / "cohorts.tsv"
    cohort_list.write_text("cohort\tvcf\n" + "".join(f"{name}\t{p.resolve()}\n" for name, p in zip(cohorts, inputs)))
    samples = [sample for path in inputs for sample in output("bcftools", "query", "-l", path).splitlines()]
    if len(set(samples)) != len(samples):
        raise ValueError("Input cohorts overlap")
    present = collections.Counter()
    alleles = collections.defaultdict(set)
    repeated = set()
    for path in inputs:
        occurrences = collections.Counter()
        for row in calls(path):
            locus = tuple(row[:2])
            occurrences[locus] += 1
            alleles[locus].add(tuple(row[2:4]))
        repeated.update(key for key, count in occurrences.items() if count > 1)
        present.update(occurrences.keys())
    merged = args.out / "bcftools-merge.vcf.gz"
    output("bcftools", "merge", "-m", "none", "-Oz", "-o", merged, *inputs)
    expected = calls(merged)
    region = "chr22:30000001-31000000"
    java = ["java", "-Xmx1g", "-jar", args.jar, "shapeit4"]
    result = {}
    for mode in ("union", "intersection"):
        dest = args.out / mode
        output(*java, "joint-input", "--cohorts", cohort_list, "--region", region, "--build", "GRCh38",
               "--sites", mode, "--out", dest, "--no-config", "--no-log")
        vc = dest / "joint.vcf.gz"
        if output("bcftools", "query", "-l", vc).splitlines() != samples:
            raise ValueError("Sample axis differs")
        want = []
        for row in expected:
            key = tuple(row[:2])
            if key in repeated or len(alleles[key]) != 1:
                continue
            if mode == "union" or present[key] == len(cohorts):
                want.append(row[:4] + genotypes(row))
        actual = calls(vc)
        if not actual or actual != want:
            raise ValueError(f"Joint {mode} differs from merged cohorts")
        result[mode] = {"samples": len(samples), "sites": len(want), "genotypes": len(samples) * len(want),
                        "missing": sum(row[4:].count("./.") for row in want)}
    phased = args.out / "direct-4.1.3.vcf.gz"
    panel = args.out / "union/joint.vcf.gz"
    output(args.executable, "--input", panel, "--region", region, "--thread", "1", "--seed", "4103", "--output", phased)
    dest = args.out / "package-4.1.3"
    output(*java, "phase-original", "--input", panel, "--region", region, "--threads", "1", "--seed", "4103",
           "--expected-version", "4.1.3", "--executable", args.executable, "--out", dest, "--no-config", "--no-log")
    direct = calls(phased)
    if not direct or calls(dest / "phased.vcf.gz") != direct:
        raise ValueError("SHAPEIT4 4.1.3 phased genotypes disagree")
    if output("bcftools", "query", "-l", phased).splitlines() != samples:
        raise ValueError("Original phasing changed samples")
    result["phase_4.1.3"] = {"sites": len(direct), "samples": len(samples),
                             "phased_fields_sha256": hashlib.sha256("\n".join("\t".join(row) for row in direct).encode()).hexdigest()}
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "phase-input", "executable", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    run(parser.parse_args())
