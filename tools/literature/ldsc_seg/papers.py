# SPDX-License-Identifier: GPL-3.0-or-later
"""Check complete published LDSC-SEG coefficient families against the packaged CLI.

Park et al., Nat Genet (2024), doi:10.1038/s41588-024-01933-1, ST.22–24.
Bujnis et al., Nat Genet (2026), doi:10.1038/s41588-026-02704-w, ST13–14 and Table 2.
Inputs are checksum-verified by the caller. This tests inference from published
coefficients and SEs. It cannot validate LD scores, fitted coefficients or SEs.
"""
import csv
import json
import math
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import NamedTuple


class Test(NamedTuple):
    family: str
    family_size: int
    trait: str
    annotation: str
    coefficient: float
    coefficient_se: float
    source_row: int
    published_p: float
    marked: bool
    rounded: bool
    published_z: float | None = None
    published_adjusted_p: float | None = None


def require(condition, message):
    if not condition:
        raise ValueError(message)


def published(dataset):
    from openpyxl import load_workbook

    # ST.27 only lists FDR-selected factor results. Its 27 rows are not a test family.
    wb = load_workbook(dataset / "P150.xlsx", read_only=True, data_only=True)
    try:
        for sheet, size in [("ST.22", 205), ("ST.23", 489), ("ST.24", 3)]:
            rows = wb[sheet].iter_rows(min_row=3, max_col=8, values_only=True)
            require(next(rows) == ("Name", "Coefficient", "Coefficient_std_error", "Coefficient_P_value",
                                   "FDR P-value", "FDR significant", "Bonferroni P-value",
                                   "Bonferroni significant"), f"Check {sheet} headers")
            for i, (name, b, se, p, _, _, adj, flag) in enumerate(rows, 4):
                require(flag in ("Yes", "No"), f"Check {sheet} flag at row {i}")
                yield Test("P150-" + sheet, size, "MetS", name, b, se, i, p,
                           flag == "Yes", False, published_adjusted_p=adj)
    finally:
        wb.close()

    wb = load_workbook(dataset / "P162.xlsx", read_only=True, data_only=True)
    try:
        for sheet, label, first, size in [("ST13", "broad", 7, 8), ("ST13", "immune", 19, 11),
                                          ("ST14", "DICE", 6, 15)]:
            col = 5 if sheet == "ST14" else 4
            rows = wb[sheet].iter_rows(min_row=first-1, max_row=first+size-1, max_col=col)
            header = [c.value for c in next(rows)]
            require(header[1:3] == ["Coefficient", "Coefficient SE"] and header[-1] == "Coefficient P"
                    and (col == 4 or header[3] == "Coefficient z-score"), f"Check {sheet} {label} headers")
            for i, row in enumerate(rows, first):
                name, b, se = (c.value for c in row[:3])
                yield Test(f"P162-{sheet}-{label}", size, "HT", name, b, se, i, row[-1].value,
                           bool(row[-1].font.bold), col == 4, row[3].value if col == 5 else None)
    finally:
        wb.close()

    def text(cell):
        return " ".join("".join(cell.itertext()).split())

    def number(cell):
        return float(text(cell).replace(" ", "").replace("−", "-").replace("×10", "e"))

    table = ET.parse(dataset / "P162.xml").find(".//table-wrap[@id='Tab2']/table")
    require(table is not None and [text(c) for c in table.findall("thead/tr/th")]
            == ["Cell type", "Coefficient", "Coefficient SE", "Coefficient P"], "Check P162 Table 2")
    for i, row in enumerate(table.findall("tbody/tr"), 1):
        name, b, se, p = row.findall("td")
        yield Test("P162-Table2", 16, "HT", text(name), number(b), number(se), i, number(p),
                   p.find(".//bold") is not None, True)


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_papers(dataset: Path, output: Path, java: str, jar: Path) -> dict:
    """Run the complete families once and audit every result in source order."""
    records = list(published(dataset))
    require(len(records) == 747 and sum(t.rounded for t in records) == 35, "Check source row counts")
    inp, out = output / "coefficients.tsv", output / "annotations"
    with inp.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(Test._fields[:6])
        writer.writerows(t[:6] for t in records)
    subprocess.run([java, "-jar", jar, "ldsc-tools", "annotations", "--input", inp,
                    "--test", "coefficient", "--correction", "bonferroni", "--out", out], check=True)
    require(json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))["exit_code"] == 0,
            "Check annotations status")
    results = read_tsv(out / "tests.tsv")
    require(len(results) == len(records), "Check annotations test count")
    families, errors, marking_differences = {}, {}, []
    with (output / "audit.tsv").open("x", encoding="utf-8", newline="") as f:
        audit = csv.writer(f, delimiter="\t", lineterminator="\n")
        audit.writerow((*Test._fields, "java_z", "java_p", "java_adjusted_p", "erfc_p",
                        "abs_p_difference", "published_p_pass", "java_pass", "marking_differs"))
        for t, result in zip(records, results):
            key = f"{t.family} row {t.source_row}"
            require(all(result[k] == str(v) for k, v in zip(Test._fields[:4], t[:4])),
                    f"Check source identity at {key}")
            z, p, adj = (float(result[k]) for k in ("z", "p", "adjusted_p"))
            z_ref = t.coefficient / t.coefficient_se
            p_ref = 0.5 * math.erfc(z_ref / math.sqrt(2))
            comparisons = [("z_ratio", z, z_ref), ("p_erfc", p, p_ref),
                           ("bonferroni_erfc", adj, min(1., p_ref * t.family_size))]
            if not t.rounded:
                comparisons.append(("published_p", p, t.published_p))
            if t.published_z is not None:
                comparisons.append(("published_z", z, t.published_z))
            if t.published_adjusted_p is not None:
                comparisons.append(("published_adjusted_p", adj, t.published_adjusted_p))
            for metric, actual, expected in comparisons:
                require(math.isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-30),
                        f"Check {metric} at {key} ({actual} vs {expected})")
                errors[metric] = max(errors.get(metric, 0.), abs(actual - expected))

            # Use reported P with the exact family denominator, even when the
            # authors' formatting or rounded display threshold gives a different call.
            passed = adj < .05
            source_pass = t.published_p * t.family_size < .05
            require(result["significant"] == str(passed).lower() and passed == source_pass,
                    f"Check Bonferroni decision at {key}")
            if passed != t.marked:
                marking_differences.append(key)
            diff = abs(p - t.published_p)
            group = families.setdefault(t.family, dict(rows=0, rounded=t.rounded, significant=0,
                                                       marked=0, max_abs_p_difference=-1.))
            group["rows"] += 1
            group["significant"] += int(passed)
            group["marked"] += int(t.marked)
            if diff > group["max_abs_p_difference"]:
                group.update(max_abs_p_difference=diff, largest_difference_row=t.source_row)
            audit.writerow((*t, z, p, adj, p_ref, diff, source_pass, passed, passed != t.marked))

    summary = read_tsv(out / "families.tsv")
    require(len(summary) == len(families) == 7 and
            {r["family"]: (int(r["family_size"]), int(r["significant"])) for r in summary}
            == {k: (v["rows"], v["significant"]) for k, v in families.items()}, "Check family totals")
    require(marking_differences == ["P162-ST14-DICE row 7", "P162-ST14-DICE row 8"],
            f"Review published markings {marking_differences}")
    print("WARNING. P162 ST14 has three bold P values but only one passes 0.05/15. "
          "Use the exact threshold. ST13 and Table 2 have rounded estimates. "
          "Inspect audit.tsv for differences.", file=sys.stderr)
    return dict(rows=len(records), families=families, rounded_rows=sum(t.rounded for t in records),
                max_abs_errors=errors, marking_differences=marking_differences,
                published_p_decision_mismatches=0, excluded="P150 ST.27 contains selected results only.")
