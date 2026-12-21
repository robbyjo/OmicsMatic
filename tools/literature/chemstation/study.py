#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit public adipose FA summaries and extract the selected R049 product/precursor ratios."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET


# Versioned public XML at https://pmc-oa-opendata.s3.amazonaws.com/{pmcid-ver}/{pmcid-ver}.xml
PINS = {
    "PMC13087407.1.xml": (195358, "e58ec91d08302b3621f42d9746c16c98d5899787d970ceefe024c0696bebe860"),
    "PMC13478473.1.xml": (178349, "0f9b70730b8f9d28068a67f684bfeccc32fed3a0a1b9fc89bdd6dc8060706a09"),
}
CLASSES = {"SFA", "MUFA", "PUFA"}
STEP = Decimal("0.01")
HALF = STEP / 2


def require(ok, message):
    if not ok:
        raise ValueError(message)


def article(path):
    size, digest = PINS[path.name]
    raw = path.read_bytes()
    require(len(raw) == size and hashlib.sha256(raw).hexdigest() == digest,
            f"Restore the pinned version of {path.name}. Size or SHA-256 mismatch.")
    return ET.fromstring(raw)


def table(source, key, header, count):
    node = source.find(f".//table-wrap[@id='{key}']")
    require(node is not None, f"Missing table {key}")
    rows = [["".join(cell.itertext()) for cell in tr] for tr in node.iter("tr")]
    require(len(rows) == count + 1 and rows[0] == header, f"Unexpected header or row count in {key}")
    result = {}
    for i, cells in enumerate(rows[1:], 2):
        require(len(cells) == len(header) and cells[0] and cells[0] not in result,
                f"Malformed or duplicate label in {key} row {i}")
        result[cells[0]] = (i, *cells[1:])
    return result


def compare(main, companion):
    # The tables use different common names and row orders. Preserve both and join on FA code only.
    require(main.keys() <= companion.keys(), "Missing companion trait")
    for trait, (i, name, n, median, mean, variance, _, _) in main.items():
        j, other, n2, median2, mean2, sd = companion[trait]
        v, s = Decimal(variance), Decimal(sd)
        require(v.as_tuple().exponent == s.as_tuple().exponent == -2 and min(v, s) >= 0,
                f"Check the printed precision or sign for {trait}")
        # Both values may be rounded independently. Include endpoints for unknown tie rules.
        vmin, vmax = max(Decimal(0), v - HALF), v + HALF
        smin, smax = max(Decimal(0), s - HALF), s + HALF
        yield dict(TRAIT=trait, KIND="class" if trait in CLASSES else "component",
                   AJHG_ROW=i, AJHG_NAME=name, AJHG_N=n, AJHG_MEDIAN=median, AJHG_MEAN=mean,
                   AJHG_VARIANCE=variance, COMPANION_ROW=j, COMPANION_NAME=other,
                   COMPANION_N=n2, COMPANION_MEDIAN=median2, COMPANION_MEAN=mean2, COMPANION_SD=sd,
                   N_MATCH=int(n == n2), MEDIAN_MATCH=int(median == median2), MEAN_MATCH=int(mean == mean2),
                   SD_SQUARED=s*s, ROUNDED_SD_SQUARED_MATCH=int((s*s).quantize(STEP, rounding=ROUND_HALF_UP) == v),
                   VARIANCE_LOW=vmin, VARIANCE_HIGH=vmax, SD_SQUARED_LOW=smin*smin, SD_SQUARED_HIGH=smax*smax,
                   ROUNDING_COMPATIBLE=int(max(vmin, smin*smin) <= min(vmax, smax*smax)))


def audit(refs):
    ajhg = article(refs / "PMC13087407.1.xml")
    related = article(refs / "PMC13478473.1.xml")
    main = table(ajhg, "tbl1", ["Adipose fatty acid", "Common name", "N", "Median", "Mean",
                                "Variance", "Adipose fatty acid h2", "Serum fatty acid h2"], 21)
    other = table(related, "Tab2", ["Fatty Acids", "Common Name", "N", "Median", "Mean", "SD"], 26)
    ratio_table = table(ajhg, "tbl2", ["Adipose fatty acid ratio", "h2"], 15)
    require(CLASSES <= main.keys(), "Check Table 1 class labels")
    components = main.keys() - CLASSES
    rows = list(compare(main, other))
    ratios, provenance = [], {}
    for label, (i, h2) in ratio_table.items():
        trait = label.split()[0]
        parts = trait.split("/")
        require(len(parts) == 2 and parts[0] != parts[1] and set(parts) <= components and trait not in provenance,
                f"Check the ratio direction and components in AJHG Table 2 row {i} ({label})")
        ratios.append(dict(TRAIT=trait, NUMERATOR=parts[0], DENOMINATOR=parts[1]))
        provenance[trait] = dict(row=i, printed_label=label, h2=h2)

    extra = {k: dict(row=i, name=name, n=n, median=m, mean=u, sd=sd)
             for k, (i, name, n, m, u, sd) in other.items() if k not in main}
    flags = ["N_MATCH", "MEDIAN_MATCH", "MEAN_MATCH", "ROUNDED_SD_SQUARED_MATCH", "ROUNDING_COMPATIBLE"]
    discrepancies = {flag: [r["TRAIT"] for r in rows if not r[flag]] for flag in flags}
    warnings = [
        "The articles report the same cohort. Comparison of summaries cannot validate chromatogram "
        "integration, calibration, participant data or the original Excel export.",
        "AJHG describes four MUFAs. The companion separates three MUFAs and one trans fat. "
        "MUFA N=502 exceeds C18:1trans N=497. Confirm class membership and missing-value rules "
        "before computing sums. The companion reports below-detection and failed-QC values as missing.",
        "The 18 components are percentages of total fatty acids. Their sample sizes vary. "
        "Do not renormalize these components to 100% or treat a sum of marginal means as a class mean.",
        "Only 15 of the 41 screened ratios are in AJHG Table 2. Use these directions on individual "
        "observations with positive denominators. Do not substitute ratios of published means.",
    ]
    if discrepancies["ROUNDED_SD_SQUARED_MATCH"]:
        warnings.append("Squaring a printed SD can differ from the reported variance. "
                        "Review ROUNDING_COMPATIBLE before interpreting differences.")
    for flag in flags:
        if flag != "ROUNDED_SD_SQUARED_MATCH" and discrepancies[flag]:
            warnings.append(f"Review {flag} for {', '.join(discrepancies[flag])}.")
    report = dict(
        sources={name: dict(bytes=size, sha256=h) for name, (size, h) in PINS.items()},
        tables={"AJHG": ["tbl1", "tbl2"], "companion": ["Tab2"]},
        row_numbers="One-based, counting the header as row 1.",
        counts=dict(components=len(components), classes=len(CLASSES), compared=len(rows),
                    companion_only=len(extra), screened_ratios=41, published_ratios=len(ratios)),
        matched={flag: len(rows) - len(discrepancies[flag]) for flag in flags},
        discrepancies=discrepancies,
        comparison="N, median and mean require identical printed values. ROUNDED_SD_SQUARED_MATCH "
                   "uses half-up rounding of the printed SD squared to two decimals. ROUNDING_COMPATIBLE "
                   "tests overlap of the variance interval and the squared SD interval, each starting "
                   "from a nonnegative value rounded to the nearest 0.01 with both endpoints included.",
        companion_only=extra, ratio_sources=provenance, warnings=warnings)
    return rows, ratios, report


def write_table(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, metavar="NEW")
    args = parser.parse_args()
    try:
        require(not args.out.exists(), "Select a new --out directory.")
        rows, ratios, report = audit(args.refs)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Restore the two versioned PMC XML files under --refs. {exc}\n")
    except (ValueError, OSError, ArithmeticError, ET.ParseError) as exc:
        parser.exit(2, f"FAIL2. Check the supplied article files and destination. {exc}\n")
    try:
        args.out.mkdir(parents=True)
        write_table(args.out / "comparison.tsv", rows)
        write_table(args.out / "ratios.tsv", ratios)
        with (args.out / "study.json").open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
    except OSError as exc:
        parser.exit(2, f"FAIL2. Discard partial outputs and retry in a new writable directory. {exc}\n")
    for warning in report["warnings"]:
        print("WARNING.", warning, file=sys.stderr)
    print(json.dumps(report["counts"]))


if __name__ == "__main__":
    main()
