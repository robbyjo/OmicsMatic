#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit P072 author logs and derived standard errors without refitting a GWAS.

Run python study.py DIR REPORT.json on the pinned analysis.md and published
workbook. Only the saved commands and published random-effect rows are used.
The script never executes author code or imputes missing cohort statistics.
"""

import argparse
from collections import Counter
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
from statistics import NormalDist
from xml.etree import ElementTree as ET
from zipfile import ZipFile


WORKBOOK = "41588_2023_1584_MOESM4_ESM.xlsx"
SOURCES = {
    "analysis.md": dict(
        url="https://raw.githubusercontent.com/GP2code/GP2-Multiancestry-metaGWAS/"
            "ae0351c1db793577e185a5244a0bd2c74878a32f/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md",
        sha256="a12fb7644c480ca09094998cfb4fd1f38f26e59c3df783e82e522c4b7906d0b3"),
    WORKBOOK: dict(
        url="https://pmc-oa-opendata.s3.amazonaws.com/PMC10786718.1/" + WORKBOOK,
        sha256="5fab8e371bca73367f6cbfb850f310ae812639a4a618ffac6921d832871ea18b"),
}
VERSION = "PLINK v1.90b6.21 64-bit (19 Oct 2020)"
FIELDS = dict(snp="MARKERNAME", a1="EA", a2="NEA", chr="CHROMOSOME", bp="POSITION", se="SE")
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
SHEET = "Supplementary Table 3 - Lead SN"
QUANTILE = NormalDist().inv_cdf


def require(ok, message):
    if not ok:
        raise ValueError(message)


def logged_run(lines, first, files, prefix, problematic, processed):
    """Use one-based line numbers in the pinned markdown console output."""
    def line(offset):
        return lines[first - 1 + offset].strip()

    options = ["--meta-analysis", *files, "+", "qt"]
    mapping = [f"--meta-analysis-{key}-field {name}" for key, name in FIELDS.items()]
    expected = ["Executing:", "~/bin/plink", *options, *" ".join(mapping).split(), "-out", prefix]
    require(line(0).split() == expected, f"Unexpected command on line {first}")
    require(line(3).split() == (VERSION + " www.cog-genomics.org/plink/1.9/").split(),
            "Unexpected PLINK release banner")
    require(line(7).split() == options and sorted(line(i) for i in range(8, 14)) == sorted(mapping)
            and line(14) == "--out " + prefix, "Command and options in effect disagree")
    require(line(17) == f"--meta-analysis: {problematic} problematic lines; see {prefix}.prob ."
            and line(18) == f"--meta-analysis: {processed} variants processed; results written to"
            and line(19) == prefix + ".meta .", "Unexpected PLINK processing totals")
    return dict(command_line=first, inputs=files, output_prefix=prefix, modifier="qt",
                problematic_lines=problematic, processed_variants=processed)


def commands(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    require(lines[428].strip() == "PLINK_RES['Z'] = norm.ppf(PLINK_RES['P(R)']/2)"
            and lines[430].strip() == "PLINK_RES['SE(R)'] = PLINK_RES['BETA(R)'].abs()/plink_dis['Z']",
            "Unexpected author SE helper")
    common = ["data/EAS.final.txt.gz", "data/AMR.final.txt.gz", "data/FINN.final.txt.gz"]
    full = ["data/EUR.final.txt.gz", *common, "data/23AFR.final.txt.gz",
            "data/23EAS.final.txt.gz", "data/23AMR.final.txt.gz"]
    public = ["data/EUR.final.no23.txt.gz", *common]
    return dict(version=VERSION, fields=FIELDS,
                full=logged_run(lines, 1122, full, "output/PD_MAMA.PLINK", 1246758, 21315322),
                no23=logged_run(lines, 1269, public, "output/PD_MAMA.no23.PLINK", 30736, 9019115))


def sheet_rows(path):
    with ZipFile(path) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).find(NS + "sheets")
        require(sheets[2].get("name") == SHEET, "Unexpected sheet 3")
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        labels = ["".join(el.text or "" for el in item.iter(NS + "t")) for item in strings]
        grid = ET.fromstring(book.read("xl/worksheets/sheet3.xml"))
    cells = {}
    for cell in grid.iter(NS + "c"):
        value = cell.findtext(NS + "v")
        if value is not None:
            cells[cell.get("r")] = labels[int(value)] if cell.get("t") == "s" else value
    require([cells[c + "1"] for c in "ACDEFGMNOQ"] ==
            ["Method", "rsID", "CHR", "BP", "A1", "A2", "BETA(RE)", "SE(RE)", "P(RE)", "I2"],
            "Unexpected random-effect header")
    require(all(cells[f"A{i}"] == "Random-effect" for i in range(2, 154))
            and all(cells[f"A{i}"] == "MR-MEGA" for i in range(154, 283)),
            "Unexpected study method boundaries")
    return [(i, cells[f"C{i}"], *(Decimal(cells[c + str(i)]) for c in "MNO"))
            for i in range(2, 154)]


def inverse_check(beta, se, p, divisor):
    """Use independent rounding bounds, treating trailing zeros as suppressed."""
    if not (beta.is_finite() and se.is_finite() and p.is_finite()
            and beta != 0 and se > 0 and 0 < p < Decimal("0.5")):
        return dict(status="undefined")
    db, ds = Decimal("0.00005"), Decimal("0.000000005")
    dp = Decimal("0.005").scaleb(p.adjusted())
    if p - dp <= 0 or p + dp >= Decimal("0.5"):
        return dict(status="undefined")

    def implied(magnitude, probability):
        return float(magnitude) / abs(QUANTILE(float(probability / divisor)))

    point = implied(abs(beta), p)
    low = implied(max(abs(beta) - db, 0), p - dp)
    high = implied(abs(beta) + db, p + dp)
    if not all(math.isfinite(x) for x in (low, point, high)):
        return dict(status="undefined")
    if float(se - ds) <= point <= float(se + ds):
        status = "reported_precision"
    elif low <= float(se + ds) and high >= float(se - ds):
        status = "compatible_with_input_rounding"
    else:
        status = "mismatch"
    return dict(status=status, implied_se=point, absolute_error=abs(point - float(se)),
                rounding_interval=[low, high])


def summarize(rows, key):
    counts = Counter(row[key]["status"] for row in rows)
    valid = [r for r in rows if r[key]["status"] != "undefined"]
    worst = max(valid, key=lambda r: r[key]["absolute_error"], default=None)
    return dict(counts={k: counts[k] for k in ("reported_precision", "compatible_with_input_rounding",
                                            "mismatch", "undefined")},
                max_abs_error=worst[key]["absolute_error"] if worst else None,
                max_error_sheet_row=worst["row"] if worst else None)


def audit(directory):
    for filename, source in SOURCES.items():
        digest = hashlib.sha256((directory / filename).read_bytes()).hexdigest()
        require(digest == source["sha256"], "Unexpected SHA-256 for " + filename)
    runs = commands(directory / "analysis.md")
    values = sheet_rows(directory / WORKBOOK)
    # Infer common precision from the most detailed entries in each pinned column.
    require(max(-b.as_tuple().exponent for _, _, b, _, _ in values) == 4
            and max(-s.as_tuple().exponent for _, _, _, s, _ in values) == 8
            and max(len(p.as_tuple().digits) for _, _, _, _, p in values) == 3,
            "Unexpected precision in the random-effect table")
    rows = [dict(row=i, rsid=name, two_sided=inverse_check(b, s, p, 2),
                 undivided_p_diagnostic=inverse_check(b, s, p, 1)) for i, name, b, s, p in values]
    two_sided = summarize(rows, "two_sided")
    warnings = [
        "The saved helper assigns Z to PLINK_RES at line 429 but references plink_dis at line 431. "
        "The written denominator does not establish the calculation used in the workbook.",
        "The undivided P calculation is a diagnostic only. The paper describes two-sided P values.",
        "No original cohort-level GWAS refit was performed. The workbook contains pooled estimates.",
    ]
    counts = two_sided["counts"]
    if counts["mismatch"] or counts["undefined"]:
        warnings.insert(0, f"{counts['mismatch']} two-sided inverse-normal SE mismatches beyond rounding, "
                        f"{counts['undefined']} undefined among {len(rows)} published rows.")
    return dict(status="VERIFIED_WITH_DISCREPANCIES" if counts["mismatch"] or counts["undefined"]
                else "VERIFIED_WITH_CAVEATS", warnings=warnings, sources=SOURCES,
                verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                article="https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/", runs=runs,
                sheet=SHEET, analyzed="C2:C153 and M2:O153", random_effect_entries=len(rows),
                excluded="MR-MEGA rows 154-282. No inferred remapping of columns.",
                rounding="Half a unit at 4 decimal places for beta, 8 for SE, 3 significant figures for P.",
                two_sided_formula="abs(BETA(RE)) / abs(Phi^-1(P(RE)/2))",
                diagnostic_formula="abs(BETA(RE)) / abs(Phi^-1(P(RE)))",
                two_sided=two_sided, undivided_p_diagnostic=summarize(rows, "undivided_p_diagnostic"),
                rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    require(not args.report.exists(), "Refusing to overwrite a report")
    report = audit(args.directory)
    with args.report.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(report["status"], *report["warnings"], sep="\n")


if __name__ == "__main__":
    main()
