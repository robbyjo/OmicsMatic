# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline validation of MAGMA gene-property adjustments in Park et al. (P150).

Methods, https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/#Sec25
ST.25 and ST.26 contain all GTEx tissues and BrainSpan stages, respectively.
The workbook calls its adjustment FDR. We test agreement with BH explicitly.
The published raw cutoffs are rounded, so keep them separate from 0.05 / n.
"""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile


URL = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/"
       "41588_2024_1933_MOESM4_ESM.xlsx")
SHA256 = "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506"
# Supplement number, panel, tests, genes per test, Methods cutoff, hits by method.
PANELS = (
    (25, "GTEx", 54, 16312, "9.26e-4", {"bh": 11, "bonferroni": 8, "fixed": 8}),
    (26, "BrainSpan", 11, 13021, "0.005", {"bh": 3, "bonferroni": 3, "fixed": 3}),
)
HEADER = ["Tissue", "N genes", "Beta", "Beta STD", "SE", "P-value", "FDR P-value",
          "FDR significant", "Bonferroni P-value", "Bonferroni significant"]
RESULT = "family trait kind id p_column p method n_tests alpha adjusted_p significant".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_sheet(book, strings, number, count, genes):
    # The pinned workbook has an index sheet followed by ST.1 through ST.51.
    sheets = ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")
    require(sheets[number].get("name") == f"ST.{number}", "Unexpected sheet order")
    sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{number + 1}.xml"))
    rows = {}
    for row in sheet.findall("{*}sheetData/{*}row"):
        r = int(row.get("r"))
        if r < 3:
            continue
        cells = {c.get("r"): c for c in row.findall("{*}c")}
        values = []
        for column in "ABCDEFGHIJ":
            cell = cells[f"{column}{r}"]
            val = cell.findtext("{*}v")
            values.append(strings[int(val)] if cell.get("t") == "s" else val)
        require(r not in rows, f"Duplicate row {r}")
        rows[r] = values
    require(set(rows) == set(range(3, count + 4)) and rows[3] == HEADER,
            f"Unexpected columns or size in ST.{number}")
    records = {}
    labels = set()
    for r in range(4, count + 4):
        name, n, _, _, _, raw, fdr, hit_fdr, bon, hit_bon = rows[r]
        require(name and name not in labels and int(n) == genes, f"Invalid ST.{number} row {r}")
        labels.add(name)
        require(all(0 <= float(p) <= 1 for p in (raw, fdr, bon)), "Invalid probability")
        require(hit_fdr in ("Yes", "No") and hit_bon in ("Yes", "No"), "Invalid published flag")
        # Stable row IDs avoid changing tissue names or splitting them on spaces.
        records[f"ST{number}_r{r}"] = {
            "p": raw, "bh": [float(fdr), hit_fdr == "Yes"],
            "bonferroni": [float(bon), hit_bon == "Yes"],
        }
    return records


def prepare(archive: Path, directory: Path):
    data = archive.read_bytes()
    require(hashlib.sha256(data).hexdigest() == SHA256, "Unexpected P150 workbook SHA-256")
    require(not any(directory.iterdir()), "Expected an empty input directory")
    with ZipFile(io.BytesIO(data)) as book:
        strings = ["".join(si.itertext()) for si in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        expected = {label: read_sheet(book, strings, number, n, genes)
                    for number, label, n, genes, _, _ in PANELS}
    with (directory / "manifest.tsv").open("x", encoding="utf-8", newline="") as f:
        manifest = csv.writer(f, delimiter="\t", lineterminator="\n")
        manifest.writerow("family trait kind results p_column method alpha n_tests".split())
        for number, label, n, _, cutoff, hits in PANELS:
            filename = f"ST{number}.gsa.out"
            with (directory / filename).open("x", encoding="utf-8", newline="") as g:
                table = csv.writer(g, delimiter="\t", lineterminator="\n")
                table.writerow(["VARIABLE", "TYPE", "P"])
                for key, row in expected[label].items():
                    table.writerow([key, "COVAR", row["p"]])
            for method in hits:
                alpha = cutoff if method == "fixed" else "0.05"
                manifest.writerow([f"P150_{label}_{method}", "MetS", "property", filename,
                                   "P", method, alpha, n])
    (directory / "expected.json").write_text(json.dumps(expected), encoding="utf-8")


def check(directory: Path, output: Path):
    expected = json.loads((directory / "expected.json").read_text(encoding="utf-8"))
    actual = {}
    with (output / "results.tsv").open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames == RESULT, "Unexpected Java results header")
        for row in reader:
            key = (row["family"], row["id"])
            require(key not in actual and None not in row and None not in row.values(),
                    f"Duplicate or malformed Java result {key}")
            actual[key] = row

    summaries = {}
    for number, label, n, genes, cutoff, hits in PANELS:
        records = expected[label]
        require(set(records) == {f"ST{number}_r{r}" for r in range(4, n + 4)},
                f"Missing reference rows for {label}")
        for method, count in hits.items():
            family = f"P150_{label}_{method}"
            alpha = float(cutoff) if method == "fixed" else 0.05
            positives = 0
            max_error = 0.0
            for key, ref in records.items():
                row = actual.pop((family, key), None)
                where = f"{family} {key}"
                require(row is not None, f"Missing Java result {where}")
                require(row["trait"] == "MetS" and row["kind"] == "property"
                        and row["p_column"] == "P" and row["method"] == method
                        and int(row["n_tests"]) == n and float(row["alpha"]) == alpha
                        and float(row["p"]) == float(ref["p"]), f"Input mismatch {where}")
                if method == "fixed":
                    require(row["adjusted_p"] == "NA", f"Unexpected adjustment {where}")
                    significant = float(ref["p"]) < alpha
                    require(significant == ref["bonferroni"][1],
                            f"Published cutoff and workbook disagree at {where}")
                else:
                    value = float(row["adjusted_p"])
                    target, significant = ref[method]
                    require(0 <= value <= 1 and math.isclose(value, target, rel_tol=1e-12, abs_tol=1e-25),
                            f"Adjusted P mismatch {where}")
                    max_error = max(max_error, abs(target - value))
                require(row["significant"] == str(significant).lower(), f"Flag mismatch {where}")
                positives += int(significant)
            require(positives == count, f"Hit count mismatch {family}")
            summaries[family] = {
                "sheet": f"ST.{number}", "tests": n, "genes_per_test": genes, "alpha": alpha,
                "significant": positives, "flags_matched": n,
                "max_abs_adjusted_error": None if method == "fixed" else max_error,
            }
    require(not actual, "Unexpected Java results outside the six P150 comparisons")
    return {"url": URL, "sha256": SHA256, "unique_tests": 65, "checks": summaries}
