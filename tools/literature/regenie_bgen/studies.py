# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R047 Table S9 allele definitions with entirely artificial genotypes and traits."""

import csv
from hashlib import sha256
import math
from pathlib import Path
import struct
import subprocess
from typing import NamedTuple
import xml.etree.ElementTree as ET
import zipfile
import zlib

from openpyxl import load_workbook


TABLES = (
    ("S9a", "a.QuantitativeTraits", "QT", 23454, 16769, 68, 683),
    ("S9b", "b.BinaryDiseaseOutcomes", "BT", 5220, 3983, 228, 127),
)
N = 12
CASE = (1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _text(element):
    return " ".join("".join(element.itertext()).split())


def _methods(inputs):
    """The caller checks the hashes of the article, supplement and Table S9 workbook."""
    article = _text(ET.parse(inputs / "R047.xml").getroot())
    with zipfile.ZipFile(inputs / "R047.docx") as book:
        paragraphs = ET.fromstring(book.read("word/document.xml")).findall(".//{*}p")
    _require(all(x in article for x in (
        "28,674 genome-wide significant", "Human reference genome data GRCh38",
        "Trans-ancestry meta-GWAS results for 68 quantitative traits (a) and 228 ICD-10 disease outcomes (b)",
    )), "Check R047 Table S9 description")
    # In the source XML, 14 and 19 following software names are citations.
    _require(all(x in _text(paragraphs[203]) for x in (
        "GraphTyper were converted to biallelic BGEN14 1.2 format files",
        "AAScore < 0.15", "Pass ratio < 0.05", "ABhet < 0.175", "ABhom < 0.9",
        "QD > 6 and QUAL < 10", "minor allele count < 25",
        "Hardy-Weinberg equilibrium test P < 1e-100", "missingness rate > 0.1",
    )), "Check R047 BGEN conversion and cohort QC")
    _require(all(x in _text(paragraphs[206]) for x in (
        "autosomal and chromosome X were performed using REGENIE19", "Step 2 of REGENIE",
        "genotype-derived sex, age at baseline, sequencing centre",
        "first 20 genotype ancestry principal components",
    )), "Check R047 within-cohort model")
    _require("fixed-effects meta-analysis using Metal and the inverse-variance weighted method"
             in _text(paragraphs[212]), "Check R047 meta-analysis")
    return {
        "genotypes": "GraphTyper VCF converted to biallelic BGEN 1.2. Study REGENIE version unspecified.",
        "qc": "GraphTyper filters and cohort exclusions for MAC < 25, HWE P < 1e-100 or missingness > 0.1.",
        "analysis": "Autosomes and X within cohorts, followed by ancestry meta-analysis with METAL.",
        "scope": "Only the marker definitions and trait labels come from R047. The 12 artificial samples, "
                 "probabilities, outcomes, covariates and LOCO values have no connection to participants. "
                 "The diagnostic MAC cutoff of 1 does not reproduce study QC or association estimates.",
    }


class Row(NamedTuple):
    key: str
    number: int
    marker: str
    chrom: int
    pos: int
    ref: str
    alt: str
    phenotype: str


def _records(sheet, table, size, distinct, traits, x_rows):
    rows = sheet.iter_rows(values_only=True)
    title = next(rows)[0]
    header = next(rows)
    _require(title.startswith(f"Table {table}.") and f"for {traits} " in title and
             header[:6] == ("MARKERNAME", "NOVEL", "CHROMOSOME", "POSITION", "EA", "NEA"),
             f"Check R047 {table} headers")
    phenotype, ident = header.index("PHENOTYPE"), header.index("ID")
    result = []
    for i, row in enumerate(rows, 3):
        key = f"R047-{table}-{i}"
        marker, _, chrom, pos, ea, nea = row[:6]
        _require(marker == f"{chrom}:{pos}:{nea}:{ea}" and row[ident] == f"chr{chrom}_{pos}_{nea}_{ea}"
                 and isinstance(pos, int) and pos > 0 and (chrom == "X" or chrom in range(1, 23))
                 and ea and nea and ea != nea and set(ea + nea) <= set("ACGT") and row[phenotype],
                 f"Check marker, position, ALT=EA, REF=NEA and phenotype in {key}")
        result.append(Row(key, i, marker, 23 if chrom == "X" else chrom, pos, nea, ea, row[phenotype]))
    _require(len(result) == size and len({r.marker for r in result}) == distinct
             and len({r.phenotype for r in result}) == traits and sum(r.chrom == 23 for r in result) == x_rows
             and {r.chrom for r in result} == set(range(1, 24)), f"Check R047 {table} coverage")
    return sorted(result, key=lambda r: (r.chrom, r.pos, r.number))


def _synthetic_inputs(output):
    """Create shared artificial inputs. No source phenotype values or participant data are used."""
    def write(name, lines):
        (output / name).write_bytes(("\n".join(lines) + "\n").encode("ascii"))

    ids = [f"fiction{i} person{i}" for i in range(N)]
    write("synthetic.sample", ["ID_1 ID_2 missing sex", "0 0 0 D"] +
          [f"{key} 0 {1 + i % 2}" for i, key in enumerate(ids)])
    write("synthetic-traits.txt", ["FID IID QT BT"] +
          [f"{key} {(i * 7) % 13} {CASE[i]}" for i, key in enumerate(ids)])
    write("synthetic-covariates.txt", ["FID IID AGE"] +
          [f"{key} {30 + (i * 3) % 7}" for i, key in enumerate(ids)])
    predictions = ["FID_IID " + " ".join(k.replace(" ", "_") for k in ids)]
    for chrom in range(1, 24):
        predictions.append(str(chrom) + " " + " ".join(str(((i + chrom) % 9 - 4) / 100) for i in range(N)))
    write("synthetic.loco", predictions)


def _probabilities(row):
    # Integer 8-bit REF/REF and REF/ALT probabilities. Repeated markers get identical
    # probabilities, independently of phenotype, effect sizes and published frequencies.
    seed = sha256(row.marker.encode("ascii")).digest()
    nonpar = row.chrom == 23 and 2781480 <= row.pos <= 155701382
    for i in range(N):
        err = 1 + seed[i] % 24
        if i % 2 == 0 and nonpar:
            yield (255 - err if i % 4 == 0 else err), 0
        elif i % 3 == 0:
            yield 255 - err, err
        elif i % 3 == 1:
            yield err, 255 - err
        else:
            yield 0, err


def _write_bgen(path, records):
    def field(s, fmt="<H"):
        data = s.encode("ascii")
        return struct.pack(fmt, len(data)) + data

    with path.open("xb") as stream:
        stream.write(struct.pack("<IIII4sI", 20, 20, len(records), N, b"bgen", 9))
        for row in records:
            stream.write(field(row.marker) + field(row.key) + field(str(row.chrom)))
            stream.write(struct.pack("<IH", row.pos, 2) + field(row.ref, "<I") + field(row.alt, "<I"))
            raw = (struct.pack("<IHBB", N, 2, 2, 2) + bytes([2] * N + [0, 8])
                   + b"".join(bytes(pair) for pair in _probabilities(row)))
            packed = zlib.compress(raw, level=0)
            stream.write(struct.pack("<II", len(packed) + 4, len(raw)) + packed)


def _expect(row, binary):
    pairs = list(_probabilities(row))
    # Score the implied third probability exactly on the integer grid, independently
    # of the Java double-precision decoder.
    numerators = [2 * (255 - a - b) + b for a, b in pairs]
    af = sum(numerators) / (2 * N * 255)
    variance = sum((4 * (255 - a - b) + b) * 255 - g * g
                   for (a, b), g in zip(pairs, numerators)) / 255**2
    info = 1 - variance / (2 * N * af * (1 - af))
    nonpar = row.chrom == 23 and 2781480 <= row.pos <= 155701382
    an = 2 * N - (N // 2 if nonpar else 0)
    ac = sum(g if nonpar and i % 2 == 0 else 2 * g for i, g in enumerate(numerators)) / 510
    expected = dict(BITS=8, N_OBSERVED=N, AN=an, AC=ac, MAC=min(ac, an - ac), A1FREQ=af,
                    MEAN_DOSAGE=2 * af, POSTERIOR_VARIANCE_SUM=variance, INFO=info)
    if binary:
        for group, code in (("CASES", 1), ("CONTROLS", 0)):
            selected = [g for g, outcome in zip(numerators, CASE) if outcome == code]
            expected["N_" + group] = len(selected)
            expected["A1FREQ_" + group] = sum(selected) / (510 * len(selected))
    return expected


def _test(java, jar, output, table, trait, records):
    file = output / f"synthetic-{table}.bgen"
    _write_bgen(file, records)
    dest = output / f"synthetic-{table}"
    command = [java, "-jar", jar, "regenie-tools", "--method", trait.lower() + "-java",
               "--format", "bgen", "--genotypes", file, "--sample", output / "synthetic.sample",
               "--phenotypes", output / "synthetic-traits.txt", "--phenotype-columns", trait,
               "--covariates", output / "synthetic-covariates.txt", "--covariate-columns", "AGE",
               "--loco", output / "synthetic.loco", "--genome-build", "b38", "--allele-order", "first",
               "--min-mac", "1", "--out", dest, "--no-config", "--no-log"]
    run = subprocess.run(command, capture_output=True, timeout=240)
    if run.returncode:
        raise RuntimeError(f"Check {table} synthetic Java analysis: {run.stderr[-600:]}")
    with (dest / "excluded.tsv").open(encoding="utf-8") as excluded:
        _require(not list(csv.DictReader(excluded, delimiter="\t")), f"Unexpected exclusions in {table}")
    with (dest / "results.tsv").open(encoding="utf-8") as results, \
            (dest / "dosages.tsv").open(encoding="utf-8") as doses:
        for row, fit, values in zip(records, csv.DictReader(results, delimiter="\t"),
                                    csv.DictReader(doses, delimiter="\t"), strict=True):
            for item in (fit, values):
                _require((item["ID"], item["CHROM"], item["GENPOS"]) == (row.key, str(row.chrom), str(row.pos)),
                         f"Check row identity in {row.key}")
            _require((fit["ALLELE0"], fit["ALLELE1"], fit["TEST"], int(fit["N"])) == (row.ref, row.alt, "ADD", N)
                     and all(math.isfinite(float(fit[k])) for k in ("BETA", "SE", "CHISQ", "LOG10P"))
                     and float(fit["SE"]) > 0, f"Check alleles, sample size and artificial fit for {row.key}")
            expected = _expect(row, trait == "BT")
            for key, value in expected.items():
                _require(abs(float(values[key]) - value) < 1e-11, f"Check {row.key} dosage {key}")
            for key in ("A1FREQ", "INFO"):
                _require(abs(float(fit[key]) - expected[key]) < 1e-11, f"Check {row.key} result {key}")
            yield [row.key, table, row.number, row.phenotype, row.marker, row.chrom, row.pos, row.ref, row.alt,
                   fit["ALLELE0"], fit["ALLELE1"], N, expected["A1FREQ"], fit["A1FREQ"],
                   expected["INFO"], fit["INFO"], values["AN"], values["AC"], values["MAC"]]


def check_studies(inputs: Path, check: Path, java: str, jar: Path) -> dict:
    """Run both artificial analyses and preserve a separate audit row for each published association."""
    methods = _methods(inputs)
    _synthetic_inputs(check)
    seen, summaries = set(), {}
    snps = 0
    book = load_workbook(inputs / "R047.xlsx", read_only=True, data_only=True)
    try:
        with (check / "study-audit.tsv").open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["row_id", "table", "worksheet_row", "phenotype", "marker", "chrom", "position",
                             "NEA_REF", "EA_ALT", "java_allele0", "java_allele1", "synthetic_n",
                             "synthetic_af", "java_synthetic_af", "synthetic_info", "java_synthetic_info",
                             "synthetic_an", "synthetic_ac", "synthetic_mac"])
            for table, sheet, trait, count, distinct, phenotypes, x_rows in TABLES:
                records = _records(book[sheet], table, count, distinct, phenotypes, x_rows)
                checked = sorted(_test(java, jar, check, table, trait, records), key=lambda row: row[2])
                _require(len(checked) == len(records), f"Missing artificial results for {table}")
                writer.writerows(checked)
                seen.update(row.marker for row in records)
                snps += sum(len(row.ref) == len(row.alt) == 1 for row in records)
                summaries[table] = dict(sheet=sheet, rows=len(checked), phenotype_count=phenotypes,
                                        distinct_markers=distinct, x_rows=x_rows, method=trait.lower() + "-java")
    finally:
        book.close()
    rows = sum(info["rows"] for info in summaries.values())
    _require(rows == 28674 and len(seen) == 20335 and snps == 22436, "Check R047 aggregate counts")
    return dict(rows=rows, per_sheet=summaries, distinct_markers=len(seen), snp_rows=snps,
                longer_allele_rows=rows - snps, x_rows=sum(r["x_rows"] for r in summaries.values()),
                artificial_dosages=True, artificial_samples=N, study_regressions_reproduced=False, methods=methods)
