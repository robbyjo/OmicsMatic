"""Compare complete WHRadjBMI Snakefile and packaged scores, then compare identified labels with Table S1."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile


NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
DATA_COLUMNS = ("beta", "beta_se", "pvalue")
EXPECTED_ROWS = (5, 7, 36, 41, 46, 47, 55, 82, 96, 105, 106)
PAPER_COHORT = {"KOBS": "KOBS", "CRYO": "CRYO/MZ twins", "RYSA": "RYSA"}
# Prespecified spelling-only alignments. Do not merge subtypes or infer biological aliases.
RYSA_LABELS = {"adipocyte": "Adipocyte", "b_cell": "B", "endothelial": "Endothelial",
               "macrophage": "Macrophage", "mast_cell": "Mast", "monocyte": "Monocyte",
               "nk_cell": "NK", "t_cell": "T"}


def publication(workbook, cohort):
    with workbook.open("rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != "5318f1443ae80fd4e4eeff95dc332448696811ead5c54b1ba6fc4a5836b13e6b":
            raise ValueError("Expected the original published Table S1 workbook")
    with ZipFile(workbook) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = {}
    tests = 0
    for row in sheet.findall(".//m:row", NS):
        vals = []
        for cell in row:
            value = cell.findtext("m:v", None, NS)
            if value is not None:
                vals.append(strings[int(value)] if cell.get("t") == "s" else value)
        if len(vals) != 7 or vals[0] not in {"WHRadjBMI", "T2D", "MASLD"}:
            continue
        tests += 1
        if vals[:2] == ["WHRadjBMI", PAPER_COHORT[cohort]]:
            rows[vals[2]] = dict(zip(DATA_COLUMNS + ("padj",), map(float, vals[3:])))
            rows[vals[2]]["table_row"] = int(row.get("r"))
    if tests != 108 or len(rows) != (14 if cohort == "RYSA" else 11):
        raise ValueError("Unexpected publication endpoints")
    if cohort == "KOBS" and tuple(r["table_row"] for r in rows.values()) != EXPECTED_ROWS:
        raise ValueError("Unexpected KOBS source rows")
    return rows, tests


def load_prioritization(path):
    with path.open() as f:
        reader = csv.DictReader(f, delimiter="," if path.suffix == ".csv" else "\t")
        data = {}
        for r in reader:
            if "Name" in r:
                dataset, sep, label = r["Name"].partition("__")
                if not dataset or not sep or not label:
                    raise ValueError("Unexpected original LDSC annotation name")
                r = dict(zip(DATA_COLUMNS, (r["Coefficient"], r["Coefficient_std_error"], r["Coefficient_P_value"])))
            else:
                label = r["annotation"]
            if label in data:
                raise ValueError("Duplicate annotation: " + label)
            data[label] = {col: float(r[col]) for col in DATA_COLUMNS}
            if any(not math.isfinite(value) for value in data[label].values()):
                raise ValueError("Non-finite result")
    return data


def compare(workbook, direct, packaged, private, summary, cohort, final_csv=None):
    pub, tests = publication(workbook, cohort)
    raw = load_prioritization(direct)
    pkg = load_prioritization(packaged)
    if raw.keys() != pkg.keys() or (cohort == "KOBS" and raw.keys() != pub.keys()):
        raise ValueError("Missing or mismatched software result labels")
    matches = {label: label for label in raw if label in pub}
    if cohort == "RYSA":
        for source, paper in RYSA_LABELS.items():
            if source not in raw or paper not in pub:
                raise ValueError("Expected specified RYSA label")
            matches[source] = paper
    if len(matches) != {"KOBS": 11, "CRYO": 6, "RYSA": 9}[cohort]:
        raise ValueError("Unexpected number of identified source labels")
    for row in raw.values():
        row["padj"] = min(1., tests * row["pvalue"])
    fields = ("beta", "beta_se", "pvalue", "padj")
    table = []
    for label in raw:
        entry = {"annotation": label, "published": pub.get(matches.get(label)), "original": raw[label],
                 "packaged": pkg[label]}
        table.append(entry)
    private.write_text(json.dumps(table, indent=2) + "\n")
    errors = {k: max(abs(raw[label][k]-pkg[label][k]) for label in raw) for k in DATA_COLUMNS}
    parsed_errors = None
    if final_csv is not None:
        parsed = load_prioritization(final_csv)
        if raw.keys() != parsed.keys():
            raise ValueError("Original Snakemake output parser lost annotations")
        parsed_errors = {k: max(abs(raw[label][k]-parsed[label][k]) for label in raw) for k in DATA_COLUMNS}
    adip = "adipocyte" if cohort == "RYSA" else "Adipocyte"
    result = {
        "cohort": cohort,
        "publication": {"doi": "10.1016/j.ajhg.2024.10.001", "supplement": "Table S1",
                        "total_tests": tests, "published_WHRadjBMI": pub},
        "software_concordance": {"cell_types_compared": len(raw), "numeric_fields": list(DATA_COLUMNS),
                                 "maximum_absolute_difference": errors,
                                 "original_final_csv_vs_raw_maximum_absolute_difference": parsed_errors,
                                 "all_rows_binary64_equal": all(v == 0 for v in errors.values())},
        "original_against_publication": {
            "matched_labels": matches, "unmatched_deposited_labels": sorted(raw.keys() - matches.keys()),
            "unmatched_publication_labels": sorted(pub.keys() - set(matches.values())),
            "matching_coefficient_signs": sum((raw[l]["beta"] > 0) == (pub[p]["beta"] > 0) for l,p in matches.items()),
            "matching_adjusted_significance_decisions_at_0_05":
                sum((raw[l]["padj"] < .05) == (pub[p]["padj"] < .05) for l,p in matches.items()),
            "adipocyte_top_ranked_in_both": (min(raw, key=lambda l: raw[l]["pvalue"]) == adip and
                                              min(pub, key=lambda l: pub[l]["pvalue"]) == "Adipocyte"),
            "adipocyte_padj_under_0_05_in_both": raw[adip]["padj"] < .05 and pub["Adipocyte"]["padj"] < .05,
            "max_absolute_discrepancy_vs_rounded_table": {
                k: max(abs(raw[l][k]-pub[p][k]) for l,p in matches.items()) for k in fields}
        }}
    summary.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workbook", "direct", "packaged", "private", "summary"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--cohort", choices=PAPER_COHORT, default="KOBS")
    parser.add_argument("--final-csv", type=Path, help="The source workflow's parsed prioritization.csv")
    compare(**vars(parser.parse_args()))
