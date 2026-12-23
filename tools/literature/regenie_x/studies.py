# SPDX-License-Identifier: GPL-3.0-or-later
"""Check reported chromosome X loci and study design, independently of cohort fitting."""

from collections import Counter
import csv
import math
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile

from openpyxl import load_workbook
from scipy.special import log_ndtr


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _text(element):
    return " ".join("".join(element.itertext()).split())


def _methods(inputs):
    """Verify paper-specific anchors in the checksum-pinned source versions."""
    r047 = _text(ET.parse(inputs / "R047.xml").getroot())
    with zipfile.ZipFile(inputs / "R047.docx") as book:
        paragraphs = ET.fromstring(book.read("word/document.xml")).findall(".//{*}p")
    methods = " ".join(_text(p) for p in paragraphs[201:213])
    _require("Trans-ancestry meta-GWAS results" in r047 and
             all(x in methods for x in ("biallelic BGEN", "minor allele count < 25",
                                        "chromosome X were performed using REGENIE", "genotype-derived sex",
                                        "first 20 genotype ancestry principal components",
                                        "fixed-effects meta-analysis using Metal")), "Check R047 methods")
    p074 = _text(ET.parse(inputs / "P074.xml").getroot())
    _require(all(x in p074 for x in ("using either SAIGE", "or REGENIE",
                                     "X chromosome, stratified by sex", "using GWAMA",
                                     "2,378,232 individuals, representing 69,877 AS cases")),
             "Check P074 X sample and sex-stratified analysis")
    r051 = _text(ET.parse(inputs / "R051.xml").getroot())
    _require(all(x in r051 for x in ("{0,2} in males and {0,1,2} in females",
                                     "FinnGen data release 10", "REGENIE v.2.2.4",
                                     "within non-PAR were multiplied by 2")), "Check R051 dosage conventions")
    return {
        "R047": "Joint sex covariate in cohort tests. S9 contains ancestry meta-analysis results.",
        "P074": "Sex-stratified SAIGE or REGENIE. ST3 contains combined X meta-analysis leads.",
        "R051": "FinnGen sex-specific REGENIE 2.2.4. Non-PAR male 0/2 and female 0/1/2. "
                "Doubling both beta and SE for active-allele comparisons is a separate reporting step.",
    }


def _region(pos):
    # One-based GRCh38 coordinates. No workbook lead is in the terminal gaps.
    _require(isinstance(pos, int) and 10_001 <= pos <= 156_030_895, f"Check X coordinate {pos}")
    if pos <= 2_781_479:
        return "PAR1"
    if pos >= 155_701_383:
        return "PAR2"
    return "NONPAR"


def _logp(z):
    # Evaluate -log10(2*Phi(-|z|)) even for P smaller than double precision.
    return -(math.log(2) + float(log_ndtr(-abs(z)))) / math.log(10)


def _r047(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        for table, sheet in (("S9a", "a.QuantitativeTraits"), ("S9b", "b.BinaryDiseaseOutcomes")):
            records = book[sheet].iter_rows(min_row=2, max_col=10, values_only=True)
            header = next(records)
            _require(header[:4] == ("MARKERNAME", "NOVEL", "CHROMOSOME", "POSITION")
                     and header[6:] == ("BETA", "SE", "DIRECTION", "LOG10P"), f"Check R047 {table} columns")
            for i, row in enumerate(records, 3):
                marker, _, chrom, pos, _, _, beta, se, _, reported = row
                if chrom != "X":
                    continue
                key = f"R047-{table}-{i}"
                _require(marker.startswith(f"X:{pos}:") and se > 0 and reported > 0 and
                         all(math.isfinite(v) for v in (beta, se, reported)), f"Check {key}")
                # Diagnostic assumption only. The workbook stores rounded coefficients.
                # Hold LOG10P fixed to expose discrepancies, including very small ones.
                d = 0.00005
                _require(se > d, f"Cannot bound rounded SE in {key}")
                lo = _logp(max(0., abs(beta) - d) / (se + d))
                hi = _logp((abs(beta) + d) / (se - d))
                yield (key, "R047-" + table, marker, pos, reported, _logp(beta / se),
                       lo, hi, "within" if lo <= reported <= hi else "outside")
    finally:
        book.close()


def _p074(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        records = book["ST3"].iter_rows(min_row=3, max_col=8, values_only=True)
        header = next(records)
        _require(header[:3] == ("rsID", "chr_pos", "Analysis") and header[7] == "P-value",
                 "Check P074 ST3 columns")
        leads = {}
        for i, row in enumerate(records, 4):
            marker, locus, analysis, _, _, _, _, p = row
            if analysis != "CAS_X_all":
                continue
            _require(locus.startswith("X_") and marker not in leads and 0 < p < 5e-8, f"Check P074 ST3 row {i}")
            pos = int(locus[2:])
            leads[marker] = pos
            # The rounded OR and interval cannot supply the unrounded log-odds SE.
            yield (f"P074-ST3-{i}", "P074-ST3", marker, pos, -math.log10(p), None, None, None, "no_beta_se")
        _require(leads == {"rs11091180": 43980525, "rs5991029": 20386911, "rs178707": 22030069},
                 "Check the three P074 X leads")
    finally:
        book.close()


def check_studies(inputs: Path, output: Path, java: str, jar: Path) -> dict:
    """Validate each reported row, retaining repeated loci across distinct traits."""
    methods = _methods(inputs)
    data = [*_r047(inputs / "R047.xlsx"), *_p074(inputs / "P074.xlsx")]
    request = "".join(f"{r[0]}\t{r[3]}\n" for r in data)
    (output / "positions.tsv").write_text(request, encoding="utf-8", newline="\n")
    run = subprocess.run([java, "-cp", jar, Path(__file__).with_name("AuditX.java"), "b38"],
                         input=request, text=True, stdout=subprocess.PIPE, check=True, timeout=180)
    counts = {"R047-S9a": Counter(), "R047-S9b": Counter(), "P074-ST3": Counter()}
    diagnostics = Counter()
    outside = []
    with (output / "study-audit.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["row_id", "table", "marker", "pos", "reported_neg_log10_p", "wald_neg_log10_p",
                         "rounding_low", "rounding_high", "rounding_check", "expected_region", "java_region"])
        for row, line in zip(data, run.stdout.splitlines(), strict=True):
            key, table, marker, pos, reported, reconstructed, lo, hi, status = row
            expected = _region(pos)
            actual_id, actual = line.split("\t")
            writer.writerow([*row, expected, actual])
            _require(key == actual_id and expected == actual, f"Check {key}, expected {expected}, found {line}")
            counts[table][actual] += 1
            diagnostics[status] += 1
            if status == "outside":
                outside.append(dict(row_id=key, marker=marker, reported=reported,
                                    reconstructed=reconstructed, low=lo, high=hi))
    _require(counts == {"R047-S9a": {"PAR1": 21, "NONPAR": 654, "PAR2": 8},
                        "R047-S9b": {"PAR1": 5, "NONPAR": 118, "PAR2": 4},
                        "P074-ST3": {"NONPAR": 3}}, "Unexpected GRCh38 X region totals")
    _require(diagnostics == {"within": 809, "outside": 1, "no_beta_se": 3}
             and outside[0]["row_id"] == "R047-S9a-20583", "Review the effect rounding audit")
    print("WARNING. R047 S9a row 20583 is outside the four-decimal beta and SE interval. "
          "Inspect study-audit.tsv and retain the reported value. These checks do not refit GWAS.",
          file=sys.stderr)
    return dict(rows=len(data), regions={k: dict(v) for k, v in counts.items()}, methods=methods,
                rounding_check=dict(diagnostics), outside=outside, study_regressions_reproduced=False)
