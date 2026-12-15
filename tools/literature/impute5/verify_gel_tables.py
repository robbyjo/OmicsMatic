"""Check published GEL imputation INFO and allele frequency in Shi et al., Tables 6–7."""
import argparse
import csv
import io
import json
import re
import statistics
import zipfile
from collections import Counter
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET

NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def spreadsheet_rows(contents):
    with zipfile.ZipFile(io.BytesIO(contents)) as book:
        strings = [
            "".join(el.itertext()) for el in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("s:si", NS)
        ]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
    header = {}
    rows = []
    notes = []
    for row in sheet.findall(".//s:row", NS):
        cells = {}
        for cell in row.findall("s:c", NS):
            value = cell.findtext("s:v", None, NS)
            if value is None:
                continue
            col = re.sub(r"\d+$", "", cell.get("r"))
            cells[col] = strings[int(value)] if cell.get("t") == "s" else value
        if not header:
            header = cells
            continue
        named = {header[col]: value for col, value in cells.items() if col in header}
        if named.get("GENPOS", "").isdigit():
            rows.append(named)
        elif cells:
            notes.append(named)
    return rows, notes


def key(row, fields):
    return tuple(row[f] for f in fields)


def distribution(rows):
    info = [Decimal(r["INFO"]) for r in rows]
    freq = [Decimal(r["A1FREQ"]) for r in rows]
    if any(not x.is_finite() or not (0 <= x <= 1) for x in info + freq):
        raise ValueError("Invalid published INFO or allele frequency")
    return {
        "association_rows": len(rows),
        "distinct_variant_keys": len({key(r, ("CHROM", "GENPOS", "ALLELE0", "ALLELE1")) for r in rows}),
        "distinct_trait_variant_keys": len({key(r, ("Phenotype", "CHROM", "GENPOS", "ALLELE0", "ALLELE1")) for r in rows}),
        "by_trait": dict(sorted(Counter(r["Phenotype"] for r in rows).items())),
        "min_INFO": str(min(info)),
        "median_INFO": str(statistics.median(info)),
        "max_INFO": str(max(info)),
        "quality_thresholds_descriptive": {
            str(t): {"below": sum(i < t for i in info), "equal": info.count(t), "above": sum(i > t for i in info)}
            for t in (Decimal("0.3"), Decimal("0.8"), Decimal("0.9"))
        },
    }


def verify(table6, table7):
    rare, notes = spreadsheet_rows(table6)
    all_rows = list(csv.DictReader(io.StringIO(table7.decode("utf-8-sig"))))
    by_panel = {}
    for row in all_rows:
        by_panel.setdefault(row["Panel"], []).append(row)
    if set(by_panel) != {"GEL_UKB", "HRC_UKB"}:
        raise ValueError("Unexpected Table 7 reference-panel labels")
    lookup = {}
    fields = ("Phenotype", "CHROM", "GENPOS", "ALLELE0", "ALLELE1")
    for row in by_panel["GEL_UKB"]:
        lookup.setdefault(key(row, fields), []).append(row)
    different = Counter()
    unique_matches = 0
    errors = {"INFO": [], "A1FREQ": []}
    unmatched = 0
    ambiguous = 0
    for row in rare:
        records = lookup.get(key(row, ("Phenotype", "Chromosome", "GENPOS", "REF", "ALT")), [])
        if not records:
            unmatched += 1
            continue
        if len(records) > 1:
            ambiguous += 1
            continue
        match = records[0]
        unique_matches += 1
        for field in errors:
            delta = abs(Decimal(row[field]) - Decimal(match[field]))
            errors[field].append(delta)
            different[field] += int(delta > Decimal("1e-12"))
    return {
        "table7_rows": len(all_rows), "table7_by_panel": {p: distribution(rs) for p, rs in sorted(by_panel.items())},
        "table6_coordinate_rows": len(rare), "table6_nonblank_footnote_rows": len(notes),
        "table6_literal_trait_position_allele_matches_to_GEL": unique_matches, "table6_unmatched": unmatched,
        "table6_ambiguous": ambiguous, "table6_largest_absolute_delta": {f: str(max(a)) if a else None for f, a in errors.items()},
        "table6_differences_above_1e_minus_12": dict(different)
    }


FIELDS = ("Panel", "Phenotype", "CHROM", "GENPOS", "ALLELE0", "ALLELE1", "A1FREQ", "INFO")


def write_input(records, dest):
    with dest.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def compare_package(records, directory, cutoff):
    def output(name):
        with (directory / name).open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))
    sites = output("sites.tsv")
    if len(records) != len(sites):
        raise ValueError("Packaged output has a different number of source observations")
    keys = {}
    for n, (source, site) in enumerate(zip(records, sites), 1):
        if n != int(site["input_row"]) or any(site[f] != source[f] for f in FIELDS):
            raise ValueError(f"Source value or order mismatch at observation {n}")
        info = Decimal(source["INFO"])
        expected = "ABOVE" if info > cutoff else "EQUAL" if info == cutoff else "BELOW"
        if site["info_cutoff_status"] != expected:
            raise ValueError(f"Incorrect INFO classification at observation {n}")
        for group in (("ALL", "", ""), ("PANEL", source["Panel"], ""), ("TRAIT", "", source["Phenotype"]),
                      ("PANEL_TRAIT", source["Panel"], source["Phenotype"])):
            keys.setdefault(group, []).append(source)
    groups = output("summary.tsv")
    seen = set()
    for group in groups:
        group_id = (group["scope"], group["panel"], group["trait"])
        if group_id not in keys or group_id in seen:
            raise ValueError(f"Unknown or duplicate result group {group_id!r}")
        seen.add(group_id)
        rs = keys[group_id]
        infos = [Decimal(row["INFO"]) for row in rs]
        af = [Decimal(row["A1FREQ"]) for row in rs]
        distinct = {key(r, ("CHROM", "GENPOS", "ALLELE0", "ALLELE1")) for r in rs}
        expected = dict(observations=len(rs), distinct_variants=len(distinct),
                        info_below=sum(x < cutoff for x in infos), info_equal=sum(x == cutoff for x in infos),
                        info_above=sum(x > cutoff for x in infos), info_missing=0, median_info=statistics.median(infos),
                        a1freq_observed=len(af), median_a1freq=statistics.median(af))
        for field, value in expected.items():
            if Decimal(group[field]) != value:
                raise ValueError(f"{field} differs within {group_id!r}")
    if seen != set(keys):
        raise ValueError("Missing package groups")
    return {"groups":len(seen),"summary_values_checked":9*len(seen),"source_fields_checked":len(sites)*len(FIELDS),
            "observations_and_dispositions_checked":len(sites), "all_rows":next(r for r in groups if r["scope"] == "ALL")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table6", type=Path, required=True, help="Published Supplementary Table 6 (XLSX)")
    parser.add_argument("--table7", type=Path, required=True, help="Published Supplementary Table 7 (CSV)")
    parser.add_argument("--write-input", type=Path, help="Create canonical TSV from all original Table 7 rows")
    parser.add_argument("--package-output", type=Path, help="Verify packaged panel-summary against Table 7")
    parser.add_argument("--info-cutoff", type=Decimal, default=Decimal("0.8"))
    args = parser.parse_args()
    data = args.table7.read_bytes()
    records = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    results = verify(args.table6.read_bytes(), data)
    if args.write_input:
        write_input(records, args.write_input)
    if args.package_output:
        results["normal_cli_comparison"] = compare_package(records, args.package_output, args.info_cutoff)
    print(json.dumps(results, indent=2, sort_keys=True))
