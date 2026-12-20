#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare PRS-CS-format scoring to direct PLINK 2 and independent arithmetic.

Uses the public imputed panel from check_panel.py with artificial weights and
orthogonal artificial covariates. No downloads. Retain only aggregate checks.
"""
import argparse
import collections
import gzip
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

from check_ld import SCALE, dosage_rows, sha
from check_panel import SOURCE

CHROMS = range(1, 23)
SIZE = 32
SAMPLES = 32
PCS = range(1, 11)
TOL = 2e-11
BASES = set("ACGT")


class Unavailable(Exception):
    pass


class Mismatch(Exception):
    pass


def check(ok, message):
    if not ok:
        raise Mismatch(message)


def run(command, folder, label, adapter=True):
    # Do not expose upstream logs, which can include sample IDs and local paths.
    result = subprocess.run(command, cwd=folder, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, timeout=300)
    if adapter and result.returncode == 3:
        raise Unavailable(f"{label} skipped. Restore the sealed PLINK installation and inputs.")
    check(result.returncode == 0, f"{label} exited {result.returncode}. Check the build and input options.")


def select(source):
    with gzip.open(source, "rt", encoding="ascii") as f:
        counts = collections.Counter(line.split("\t", 3)[2] for line in f if not line.startswith("#"))
    header, selected = [], {chrom: [] for chrom in CHROMS}
    with gzip.open(source, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith("#"):
                header.append(line)
                continue
            row = line.rstrip("\r\n").split("\t")
            chrom = int(row[0])
            if (chrom in selected and len(selected[chrom]) < SIZE and row[2] != "." and counts[row[2]] == 1
                    and row[3] in BASES and row[4] in BASES and row[8] == "GT:DS:GP"):
                selected[chrom].append(row)
    check(all(len(block) == SIZE for block in selected.values()), "Wrong autosomal subset size.")
    return header, selected


def prepare(folder, chrom, header, block):
    """Use a different sample order on every chromosome to test the keyed join."""
    vcf, weights = folder/"panel.vcf.gz", folder/"weights.txt"
    shift = chrom - 1
    names = header[-1].rstrip("\r\n").split("\t")

    def rotated(row):
        return row[:9] + row[9+shift:] + row[9:9+shift]

    effect = []
    with gzip.open(vcf, "wt", encoding="ascii", newline="\n") as g, weights.open(
            "x", encoding="ascii", newline="\n") as w:
        g.writelines(header[:-1])
        g.write("\t".join(rotated(names))+"\n")
        for i, row in enumerate(block):
            g.write("\t".join(rotated(row))+"\n")
            _, bp, snp, ref, alt = row[:5]
            a1, a2 = (ref, alt) if i % 2 else (alt, ref)
            beta = ((37*chrom + 19*i) % 127 + 1) / 1024 * (-1 if i % 4 < 2 else 1)
            w.write(f"{chrom}\t{snp}\t{bp}\t{a1}\t{a2}\t{beta}\n")
            effect.append((a1 == ref, beta))
    ids, dosages, info = dosage_rows(vcf)
    check(info["samples"] == SAMPLES and info["missing"] == info["gt_fallback"] == 0,
          "Expected complete diploid DS on 32 samples.")
    expected = {}
    for j, iid in enumerate(rotated(names)[9:]):
        # PLINK stores diploid DS in 1/16384 units. All weights are binary fractions.
        named = [(2*SCALE-row[j] if ref else row[j]) / SCALE for (ref, _), row in zip(effect, dosages)]
        total = math.fsum(d*b for d, (_, b) in zip(named, effect))
        expected["0", iid] = (math.fsum(named), total / (2*SIZE), total)
    return vcf, weights, ids, expected, info["fractional"]


def keyed(path, header):
    lines = path.read_text(encoding="utf8").splitlines()
    check(lines and lines[0].split("\t") == header.split(), f"Unexpected header in {path.name}.")
    values = {}
    for line in lines[1:]:
        fields = line.split("\t")
        key = tuple(fields[:2])
        check(len(fields) == len(header.split()) and key not in values, f"Invalid rows in {path.name}.")
        values[key] = fields[2:]
    check(len(values) == SAMPLES, f"Wrong participant count in {path.name}.")
    return values


def chromosome(folder, chrom, header, block, runner, home, plink, errors):
    folder.mkdir()
    vcf, weights, ids, expected, fractional = prepare(folder, chrom, header, block)
    out = folder/"java"
    run([*runner, "--operation", "score", "--home", home, "--vcf", vcf, "--dosage", "DS",
         "--weights", weights, "--chromosome", str(chrom), "--model-id", "test",
         "--missing", "omit", "--absent", "fail", "--ambiguous", "keep", "--mhc", "none",
         "--out", out], folder, f"Chromosome {chrom} scoring")
    run([plink, "--vcf", vcf, "dosage=DS", "--autosome", "--score", weights, "2", "4", "6",
         "no-mean-imputation", "list-variants", "cols=fid,nallele,denom,dosagesum,scoreavgs,scoresums",
         "--threads", "1", "--memory", "768", "--out", "direct"], folder,
        f"Direct PLINK 2 chromosome {chrom}", adapter=False)
    for path in (folder/"direct.sscore.vars", out/"result.sscore.vars"):
        check(path.read_text(encoding="ascii").splitlines() == ids, f"Unexpected scored IDs on {chrom}.")
    prefix = "#FID IID ALLELE_CT DENOM NAMED_ALLELE_DOSAGE_SUM"
    direct = keyed(folder/"direct.sscore", prefix+" SCORE1_AVG SCORE1_SUM")
    adapter = keyed(out/"result.sscore", prefix+" BETA_AVG BETA_SUM")
    check(adapter == direct and direct.keys() == expected.keys(), f"Direct score mismatch on {chrom}.")
    for key, row in direct.items():
        check(row[:2] == [str(2*SIZE)]*2, f"Wrong allele count or denominator on {chrom}.")
        for name, actual, target in zip(("named_dosage", "average", "sum"), row[2:], expected[key]):
            # PLINK 2 writes dosage totals via ddosagetoa (three decimal places).
            # Check those printed values exactly. AVG/SUM use six significant digits.
            value = float(actual)
            if name == "named_dosage":
                check(value == round(target, 3), f"Unexpected DS named dosage on {chrom}.")
            else:
                check(math.isclose(value, target, rel_tol=5.01e-6), f"Unexpected DS {name} on {chrom}.")
            errors[name] = max(errors[name], abs(value - target))
    return out, {k: float(v[-1]) for k, v in direct.items()}, fractional


def residualize(folder, totals):
    """Fit an intercept and ten shifted, scaled Walsh columns by exact orthogonal projection."""
    scores = list(totals.values())
    n = len(scores)
    mean = statistics.mean(scores)
    columns = [[-1 if (i & j).bit_count() % 2 else 1 for i in range(n)] for j in PCS]
    projections = [math.fsum(y*x for y, x in zip(scores, col)) / n for col in columns]
    coefficients = {f"PC{j}": b / j for j, b in zip(PCS, projections)}
    coefficients["(Intercept)"] = mean - math.fsum(j*j*coefficients[f"PC{j}"] for j in PCS)
    residuals = {}
    rows = []
    for i, (key, value) in enumerate(totals.items()):
        residuals[key] = value - mean - math.fsum(col[i]*b for col, b in zip(columns, projections))
        pcs = [str(j*j + j*col[i]) for j, col in zip(PCS, columns)]
        rows.append("\t".join([*key, *pcs])+"\n")
    path = folder/"pcs.tsv"
    with path.open("x", encoding="utf8", newline="\n") as f:
        f.write("\t".join(["FID", "IID", *(f"PC{j}" for j in PCS)])+"\n")
        f.writelines(reversed(rows))
    return path, residuals, coefficients


def compare(folder, runner, parts, totals, errors):
    command = [*runner, "--operation", "score-combine", "--parts", parts,
               "--scope", "autosomes", "--standardize", "sample"]
    pcs, residuals, coefficients = residualize(folder, totals)
    plain, adjusted = folder/"summed", folder/"adjusted"
    run([*command, "--out", plain], folder, "Autosomal sum")
    run([*command, "--pcs", pcs, "--out", adjusted], folder, "PC adjustment")

    def near(name, actual, expected):
        diff = abs(float(actual) - expected)
        check(diff <= TOL, f"Independent {name} mismatch.")
        errors[name] = max(errors[name], diff)

    def zscores(values):
        mean = statistics.mean(values.values())
        sd = statistics.stdev(values.values())
        return {k: (x-mean)/sd for k, x in values.items()}

    z, rz = zscores(totals), zscores(residuals)
    for dest in (plain, adjusted):
        result = keyed(dest/"scores.tsv", "FID IID ALLELE_CT DENOM BETA_SUM Z")
        check(result.keys() == totals.keys(), "Changed sample set in combined scores.")
        for k, (count, denom, value, std) in result.items():
            check(count == denom == str(2*SIZE*len(CHROMS)), "Wrong combined denominator.")
            near("autosomal_sum", value, totals[k])
            if dest == plain:
                near("sample_z", std, z[k])
            else:
                check(std == "NA", "Unexpected pre-regression standardization.")
    result = keyed(adjusted/"adjusted.tsv", "FID IID BETA_SUM RESIDUAL Z")
    check(result.keys() == totals.keys(), "Changed sample set in residuals.")
    for k, (value, residual, std) in result.items():
        near("autosomal_sum", value, totals[k])
        near("residual", residual, residuals[k])
        near("residual_z", std, rz[k])
    lines = (adjusted/"coefficients.tsv").read_text(encoding="utf8").splitlines()
    check(len(lines) == len(coefficients)+1 and lines[0] == "TERM\tESTIMATE", "Wrong coefficient table.")
    terms = dict(row.split("\t") for row in lines[1:])
    check(terms.keys() == coefficients.keys(), "Wrong regression terms.")
    for term, value in coefficients.items():
        near("coefficient", terms[term], value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "home", "vcf", "report"):
        parser.add_argument("--"+key, required=True, type=Path)
    a = parser.parse_args()
    check(not a.report.exists() and not a.report.is_symlink(), "Choose a fresh report path.")
    java, jar, home, vcf = (p.resolve(strict=True) for p in (a.java, a.jar, a.home, a.vcf))
    plink = home/"plink2/plink2.exe"
    lock = json.loads((Path(__file__).resolve().parents[1]/"plink-runtime-lock.json").read_text(encoding="utf8"))
    pins = {plink: lock["files"]["plink2/plink2.exe"], jar: sha(jar), vcf: SOURCE}
    if sha(plink) != pins[plink]:
        raise Unavailable("Restore the exact sealed PLINK 2 runtime from plink-runtime-lock.json.")
    check(sha(vcf) == SOURCE, "Restore the pinned author.vcf.gz from the panel archive.")
    runner = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--no-log", "--no-config"]
    header, selected = select(vcf)
    errors = collections.defaultdict(float)
    fractional = 0
    with tempfile.TemporaryDirectory(prefix="autosomal scores ") as dirname:
        folder = Path(dirname)
        results, scores = {}, {}
        for chrom in CHROMS:
            out, values, count = chromosome(folder/str(chrom), chrom, header, selected[chrom],
                                             runner, home, plink, errors)
            results[chrom] = out
            scores[chrom] = values
            fractional += count
        parts = folder/"parts.tsv"
        with parts.open("x", encoding="utf8", newline="\n") as f:
            f.write("CHR\tDIRECTORY\n")
            for chrom in reversed(CHROMS):
                f.write(f"{chrom}\t{results[chrom]}\n")
        totals = {k: math.fsum(scores[c][k] for c in CHROMS) for k in scores[1]}
        compare(folder, runner, parts, totals, errors)
    check(all(sha(path) == value for path, value in pins.items()), "Inputs changed during validation.")
    ambiguous = sum(row[3]+row[4] in ("AT", "TA", "GC", "CG") for b in selected.values() for row in b)
    markers = len(CHROMS)*SIZE
    report = dict(status="PASS", jar_sha256=pins[jar], plink_sha256=pins[plink], vcf_sha256=SOURCE,
                  model="synthetic per-allele weights and synthetic covariates on public DS",
                  autosomes=len(CHROMS), markers=markers, palindromic=ambiguous,
                  ref_effects=markers//2, alt_effects=markers//2, fractional_dosages=fractional,
                  samples=SAMPLES, direct_rows=len(CHROMS)*SAMPLES, direct_all_fields_equal=True,
                  dosage_checks=markers*SAMPLES, pcs=len(PCS), coefficients_checked=len(PCS)+1,
                  combined_rows=SAMPLES, adjusted_rows=SAMPLES, max_abs_errors=dict(errors),
                  named_dosage_decimals=3, score_printed_relative_tolerance=5.01e-6, combined_absolute_tolerance=TOL)
    with a.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, sort_keys=True, indent=2)
        f.write("\n")
    print("PASS", markers, "markers,", SAMPLES, "samples,", len(PCS), "synthetic PCs.")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print("SKIP3.", exc, file=sys.stderr)
        sys.exit(3)
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Restore Java, the JAR, the locked PLINK home and the public VCF. "
              "Check temporary and report directory permissions.", file=sys.stderr)
        sys.exit(3)
    except Mismatch as exc:
        print("FAIL2.", exc, "Check inputs and retry with a new report.", file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError, ArithmeticError):
        print("FAIL2. Check the runtime, selected panel and report formats. Retry with a new report.",
              file=sys.stderr)
        sys.exit(2)
