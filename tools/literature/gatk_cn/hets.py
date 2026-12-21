#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare single-case het exports with two GATK releases and independent binomial sums."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, localcontext
import json
from math import comb, isclose, isfinite
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from compare import PINS, check, digest, run, table


def records(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader((s for s in f if not s.startswith("@")), delimiter="\t"))


def independent(ref, alt, error):
    # Integer beta shapes allow binomial tails without a beta-function dependency.
    with localcontext() as ctx:
        ctx.prec = 100
        n = ref + alt + 1
        e = Decimal(error)
        distribution = [comb(n, k) * e**k * (1-e)**(n-k) for k in range(n + 1)]
        tails = sum(distribution[ref+1:]) + sum(distribution[alt+1:])
        return float(tails.ln() - (1-tails).ln())


def synthetic(folder):
    # Cover both chromosome transitions, distinct alternate bases, depth boundaries and loss of balance.
    header = ("@HD\tVN:1.6\n@SQ\tSN:1\tLN:10000\n@SQ\tSN:2\tLN:10000\n"
              "@RG\tID:GATKCopyNumber\tSM:{}\n")
    columns = "CONTIG\tPOSITION\tREF_COUNT\tALT_COUNT\tREF_NUCLEOTIDE\tALT_NUCLEOTIDE\n"
    case, normal = header.format("T") + columns, header.format("N") + columns
    ratios = header.format("T") + "CONTIG\tSTART\tEND\tLOG2_COPY_RATIO\n"
    for chrom in (1, 2):
        for i in range(1, 61):
            # Alternate between balanced and unbalanced read counts of known depth.
            n = (11, 12, 29, 30, 34, 42)[i % 6]
            a = (0, 1, 3, 5, n//2, n-2, n)[(i+chrom) % 7]
            c = (0, 5, 10, 15, 20, 25)[(i+chrom) % 6]
            normal += f"{chrom}\t{i*100}\t{n-a}\t{a}\tA\tC\n"
            case += f"{chrom}\t{i*100}\t{25-c}\t{c}\tA\t{'G' if i%7==0 else 'C'}\n"
            ratios += f"{chrom}\t{i*100 + i%4 - 2}\t{i*100+5}\t{(i%9-4)*0.006:.3f}\n"
    for name, data in (("normal", normal), ("tumor", case), ("ratios", ratios)):
        (folder / (name + ".tsv")).write_bytes(data.encode())


def verify_rows(result, original, inputs, paired, use_ratios, options):
    for filename in (["sample.hets.tsv", "sample.hets.normal.tsv"] if paired else ["sample.hets.tsv"]):
        check(table(original / filename) == table(result / filename), "Different selected counts in " + filename)
    if not paired:
        check(not (result / "sample.hets.normal.tsv").exists(), "Unexpected normal file")
    review = records(result / "site-review.tsv")
    summary, = records(result / "site-summary.tsv")
    tumor = records(inputs / "tumor.tsv")
    normal = records(inputs / "normal.tsv") if paired else [None] * len(tumor)
    spans = records(inputs / "ratios.tsv") if use_ratios else []
    check(len(review) == len(tumor) == len(normal) == int(summary["input_sites"]), "Review axis changed")
    case_min = int(options.get("--minimum-total-allele-count-case", 0))
    normal_min = int(options.get("--minimum-total-allele-count-normal", 30))
    threshold = float(options.get("--genotyping-homozygous-log-ratio-threshold", -10))
    error = options.get("--genotyping-base-error-rate", "0.05")
    scores = decisions = selected = controls = mismatches = saturated = 0
    reasons = Counter()
    for s, t, n in zip(review, tumor, normal):
        chrom, pos = t["CONTIG"], int(t["POSITION"])
        check((chrom, str(pos)) == (s["contig"], s["position"]), "Changed site")
        target = not use_ratios or any(i["CONTIG"] == chrom and int(i["START"]) <= pos <= int(i["END"])
                                       for i in spans)
        check(s["in_target"] == str(target).lower(), "Wrong target decision")
        row = n if paired else t
        ref, alt = int(row["REF_COUNT"]), int(row["ALT_COUNT"])
        if paired:
            mismatches += int(t["ALT_NUCLEOTIDE"] != n["ALT_NUCLEOTIDE"])
            check(s["normal_alt"] == n["ALT_NUCLEOTIDE"], "Changed alternate base")
        for key, sample in (("normal", n), ("case", t)):
            if sample is None:
                continue
            k = int(sample["ALT_COUNT"])
            depth = int(sample["REF_COUNT"]) + k
            check(int(s[key+"_depth"]) == depth, "Wrong depth")
            ratio = s[key+"_alt_fraction"]
            check((ratio == "NA" if depth == 0 else float(ratio) == k / depth), "Wrong fraction")
        expected = False
        if not target:
            why = "OUTSIDE_RATIOS"
        elif ref + alt < (normal_min if paired else case_min):
            why = "NORMAL_DEPTH" if paired else "CASE_DEPTH"
        else:
            scores += 1
            estimate = independent(ref, alt, error)
            observed = float(s["hom_log_ratio"])
            # Very small tails lose precision under the upstream subtraction order.
            if -20 <= estimate <= 20:
                check(isfinite(observed) and isclose(estimate, observed, abs_tol=2e-7), "Log ratio differs")
            elif not isfinite(observed):
                saturated += 1
            expected = estimate < threshold
            why = "SELECTED" if expected else "NOT_HET"
            check(expected == (observed < threshold), "Threshold decision differs from binomial check")
        if why in ("OUTSIDE_RATIOS", "NORMAL_DEPTH", "CASE_DEPTH"):
            check(s["hom_log_ratio"] == "NA", "Unexpected score for excluded observation")
        if paired:
            check(s["normal_selected"] == str(expected).lower(), "Wrong normal decision")
            controls += int(expected)
        if expected and int(s["case_depth"]) < case_min:
            expected, why = False, "CASE_DEPTH"
        if expected and int(s["case_depth"]) == 0:
            why = "SELECTED_ZERO_DEPTH"
        check(s["case_selected"] == str(expected).lower() and s["decision"] == why, "Wrong case decision")
        decisions += 1
        selected += int(expected)
        reasons[why] += 1
    check(int(summary["case_selected"]) == selected and int(summary["different_observed_alt"]) == mismatches,
          "Inconsistent count summary")
    check(summary["normal_selected"] == (str(controls) if paired else "NA"), "Wrong paired summary")
    return dict(sites=decisions, selected=selected, selected_normal=controls if paired else None, scores=scores,
                saturated=saturated, reasons=dict(reasons), status=summary["status"],
                review_sha256=digest(result / "site-review.tsv"))


def contrast(args, root, mode, version, gatk):
    folder = root / (version + "-" + mode)
    folder.mkdir()
    original, result = folder / "original", folder / "native"
    original.mkdir()
    paired = mode != "tumor"
    use_ratios = mode != "counts"
    inputs = args.inputs
    options = {}
    if mode == "custom":
        synthetic(folder)
        inputs = folder
        options = {"--minimum-total-allele-count-normal": "12", "--genotyping-base-error-rate": "0.02",
                   "--genotyping-homozygous-log-ratio-threshold": "-4"}
    if mode == "depth":
        options = {"--minimum-total-allele-count-case": "90"}
    if mode == "empty":
        options = {"--minimum-total-allele-count-normal": "100000"}
    flags = [value for item in options.items() for value in item]
    upstream = [args.java, "-Xmx1024m", "-XX:ActiveProcessorCount=2", "-Duser.language=en", "-Duser.country=US",
                "-Djava.io.tmpdir=" + str(folder), "-jar", gatk, "ModelSegments",
                "--allelic-counts", inputs / "tumor.tsv", "--output", original, "--output-prefix", "sample"]
    native = [args.java, "-jar", args.jar, "gatk-tools", "--method", "genotype-hets", "--gatk-version", version,
              "--tumor-counts", inputs / "tumor.tsv", "--out", result, "--no-config", "--no-log"]
    if paired:
        upstream.extend(["--normal-allelic-counts", inputs / "normal.tsv"])
        native.extend(["--normal-counts", inputs / "normal.tsv"])
    if use_ratios:
        upstream.extend(["--denoised-copy-ratios", inputs / "ratios.tsv"])
        native.extend(["--ratios", inputs / "ratios.tsv"])
    if mode == "depth" and version == "4.7.0.0":
        message = run(folder, upstream + flags, 3)
        check("must be set to zero in matched-normal mode" in message, "Unexpected GATK rejection")
        check("requires a zero case minimum" in run(folder, native + flags, 2) and not list(result.glob("*.tsv")),
              "Expected explicit rejection without output tables")
        return dict(status="REJECTED_PAIRED_MINIMUM", upstream_exit=3, native_exit=2)
    run(folder, upstream + flags)
    run(folder, native + flags)
    return verify_rows(result, original, inputs, paired, use_ratios, options)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for key in ("inputs", "java", "jar", "gatk419", "gatk470", "report"):
        parser.add_argument("--" + key, required=True, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    try:
        check(not args.report.exists(), "Choose a fresh report path")
        bins = {"4.1.9.0": args.gatk419, "4.7.0.0": args.gatk470}
        for version, path in bins.items():
            check(digest(path) == PINS["runtimes"][version]["jar_sha256"], "Check GATK " + version)
        inputs = {name: digest(args.inputs / name) for name in ("normal.tsv", "tumor.tsv", "ratios.tsv")}
        check(all(PINS["files"][k]["sha256"] == v for k, v in inputs.items()), "Check reference digests")
        initial = digest(args.jar)
        cases = {}
        with TemporaryDirectory() as directory:
            for version, path in bins.items():
                cases[version] = {}
                for mode in ("custom", "depth", "paired", "tumor", "counts", "empty"):
                    cases[version][mode] = contrast(args, Path(directory).resolve(), mode, version, path)
        check(digest(args.jar) == initial and all(digest(args.inputs / k) == v for k, v in inputs.items()),
              "Inputs changed during comparison")
        result = dict(status="PASS", jar_sha256=initial, inputs=inputs, cases=cases,
                      scope="Public GATK control and synthetic counts. No study genotypes or LOH decisions.")
        with args.report.open("x", encoding="utf-8") as f:
            json.dump(result, f, sort_keys=True, indent=2)
            f.write("\n")
        print("PASS. Both GATK versions checked. No LOH calls were made.")
        return 0
    except FileNotFoundError as exc:
        print("SKIP3. Restore the public inputs, Java and original release JARs.", exc, file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, ArithmeticError, subprocess.TimeoutExpired) as exc:
        print("FAIL2. Check inputs, versions, settings and output path.", exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
