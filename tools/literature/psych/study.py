#!/usr/bin/env python3
"""Extract P131 Figure 2 correlations and Supplementary Tables 4 and 5 with Python 3.11+."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import http.client
import io
import json
import math
from pathlib import Path
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile


BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/"
TABLES = "41588_2026_2735_MOESM4_ESM.xlsx"
FIGURE = "41588_2026_2735_MOESM5_ESM.xlsx"
PINS = {
    TABLES: (736795, "b2aae2080cfc9cdbde50f786d41b94e98c6f2bb09b531d75efb10af83a7152f0"),
    FIGURE: (12075, "2e057c5cefb2b98675e56c50ca842cb220db8e44d0b3cd5cc785081b5c6d3f47"),
}
TRAITS = "AF CAD HF STK HDL MSYN T2D TG GORD GSD IBS PUD AD ASTH IBD MS".split()
FIT_FIELDS = ["Factors", "BIC", "chisq", "df", "PVAL", "fit.off", "RMSR", "df_RMSR"]
# ST4 uses the same trait names in the same order. Do not infer synonyms.
ALIASES = {}
CUTOFF = 0.30


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(name, local):
    size, expected = PINS[name]
    for attempt in range(3):
        try:
            if local is None:
                request = urllib.request.Request(BASE + name, headers={"Accept-Encoding": "identity"})
                stream = urllib.request.urlopen(request, timeout=45)
            else:
                stream = (local / name).open("rb")
            with stream:
                data = stream.read(size + 1)
            break
        except (OSError, http.client.HTTPException) as error:
            if local is not None or attempt == 2:
                print(f"SKIP3. Cannot read {name} ({error}). Restore both public workbooks "
                      f"from {BASE} with --source-dir or retry online.", file=sys.stderr)
                sys.exit(3)
            time.sleep(2 ** attempt)
    require(len(data) == size and digest(data) == expected, f"Size or SHA-256 mismatch for {name}")
    return data


def sheets(data, wanted):
    """Read selected sheets from the pinned XLSX files without rounding Excel's numeric text."""
    result = {}
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        shared = ["".join(item.itertext()) for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        rels = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        targets = {r.get("Id"): r.get("Target").lstrip("/") for r in rels}
        for sheet in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet"):
            name = sheet.get("name")
            if name not in wanted:
                continue
            require(name not in result, f"Duplicate worksheet {name}")
            rid = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            target = targets[rid]
            path = target if target.startswith("xl/") else "xl/" + target
            cells = {}
            for cell in ET.fromstring(book.read(path)).findall(".//{*}c"):
                key = cell.get("r")
                raw = cell.findtext("{*}v")
                if raw is None:
                    continue
                require(key not in cells, f"Duplicate cell {name}!{key}")
                cells[key] = shared[int(raw)] if cell.get("t") == "s" else raw
            result[name] = cells
    require(set(result) == set(wanted), "Missing expected workbook sheets")
    return result


def number(cells, key):
    value = float(cells[key])
    require(math.isfinite(value), f"Nonfinite value at {key}")
    return value


def correlations(cells):
    columns = "BCDEFGHIJKLMNOPQR"
    labels = [cells[f"{c}1"] for c in columns]
    rows = [cells[f"A{i}"] for i in range(2, 19)]
    require(labels == rows == ["MDD", *TRAITS] and len(set(rows)) == 17, "Unexpected Figure 2 trait axes")
    matrix = [[number(cells, f"{c}{i}") for c in columns] for i in range(2, 19)]
    require(all(matrix[i][i] == 1 for i in range(17)), "Figure 2 diagonal differs from one")
    require(all(abs(x) <= 1 for row in matrix for x in row), "Invalid Figure 2 correlation")
    # ST4 contains the 16 physical traits. Keep their order and exclude MDD from both axes.
    subset = [row[1:] for row in matrix[1:]]
    difference = max(abs(x - subset[j][i]) for i, row in enumerate(subset) for j, x in enumerate(row))
    require(difference <= 1e-15, "Figure 2 triangle mismatch exceeds workbook precision")
    for i, row in enumerate(subset):
        for j in range(i):
            subset[j][i] = row[j]
    return [[trait, *row] for trait, row in zip(TRAITS, subset, strict=True)], difference


def loadings(cells):
    records, notes = [], {}
    for header, factors in [(3, ["ML3", "ML5", "ML4", "ML2", "ML1"]), (27, ["ML1", "ML2", "ML3", "ML4"])]:
        count = len(factors)
        columns = "BCDEF"[:count]
        for line in (header, header + 18):
            require([cells[f"{c}{line}"] for c in columns] == factors, f"Unexpected ST4 labels on row {line}")
        traits = [cells[f"A{i}"] for i in range(header + 1, header + 17)]
        require([ALIASES.get(x, x) for x in traits] == TRAITS and len(set(traits)) == 16,
                f"ST4 axes disagree with Figure 2 for {count} factors")
        reported = 0
        for i, trait in enumerate(TRAITS, header + 1):
            for col, factor in zip(columns, factors, strict=True):
                key = f"{col}{i}"
                value = "NA"
                if key in cells:
                    value = number(cells, key)
                    require(abs(value) >= CUTOFF, f"Unexpected sub-threshold loading at ST4!{key}")
                    reported += 1
                records.append([count, trait, factor, value])
        require(reported == 14, f"Unexpected number of reported ST4 loadings for {count} factors")
        variance = {}
        for line, label in enumerate(["SS loadings", "Proportion Var", "Cumulative Var"], header + 19):
            require(cells[f"A{line}"] == label, f"Incorrect ST4 contribution label on row {line}")
            variance[label] = [number(cells, f"{c}{line}") for c in columns]
        notes[str(count)] = dict(columns=factors, reported=reported, unreported=count * len(TRAITS) - reported,
                                 contribution_rows=variance)
    return records, notes


def fit_indices(cells):
    columns = "ABCDEFGH"
    require([cells[f"{c}2"] for c in columns] == FIT_FIELDS, "Unexpected ST5 header")
    records = []
    for i, k in [(3, 4), (4, 5)]:
        row = [number(cells, f"{c}{i}") for c in columns]
        df = ((len(TRAITS) - k) ** 2 - len(TRAITS) - k) // 2
        require(row[0] == k and row[3] == df, f"Unexpected ST5 factor count or degrees of freedom on row {i}")
        row[0], row[3] = k, df
        records.append(row)
    return records


def tsv(header, rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="New output directory")
    parser.add_argument("--source-dir", type=Path, help="Optional folder with both original P131 workbooks")
    args = parser.parse_args()
    require(not args.out.exists(), "Select a new output directory")
    corr, difference = correlations(sheets(fetch(FIGURE, args.source_dir), {"Figure 2"})["Figure 2"])
    tables = sheets(fetch(TABLES, args.source_dir), {"ST4", "ST5"})
    pattern, notes = loadings(tables["ST4"])
    fit = fit_indices(tables["ST5"])
    outputs = {
        "p131.tsv": tsv(["trait", *TRAITS], corr),
        "st4.tsv": tsv(["factors", "trait", "factor", "loading"], pattern),
        "st5.tsv": tsv(["factors", *FIT_FIELDS[1:]], fit),
    }
    provenance = dict(
        paper_id="P131", doi="10.1038/s41588-026-02735-3", pmcid="PMC13553304.1",
        sources={name: dict(url=BASE + name, bytes=n, sha256=sha) for name, (n, sha) in PINS.items()},
        figure_2=dict(range="C3:R18", excluded="MDD", traits=TRAITS, max_asymmetry=difference,
                      policy="Check both triangles within 1e-15, then mirror the lower triangle with no rounding."),
        st4=dict(sheets="ST4 rows 4-19 and 28-43", aliases=ALIASES, cutoff=CUTOFF, models=notes,
                 missing="NA marks blank cells. Do not substitute zero.", scale="Published to three decimal places."),
        st5=dict(range="ST5!A2:H4", scope="Transcribed fit statistics without recomputation."),
        outputs={name: dict(bytes=len(data), sha256=digest(data)) for name, data in outputs.items()},
    )
    args.out.mkdir(parents=True)
    for name, data in outputs.items():
        with (args.out / name).open("xb") as target:
            target.write(data)
    with (args.out / "provenance.json").open("x", encoding="utf-8", newline="\n") as target:
        json.dump(provenance, target, indent=2, allow_nan=False)
        target.write("\n")
    print("WARNING. Use these published correlations for a secondary analysis. The original LDSC covariance "
          "input is unavailable. ST4 blank loadings are unreported. Check provenance.json.", file=sys.stderr)
    print(f"Verified both P131 workbooks. Wrote 16 traits, {len(pattern)} ST4 entries and {len(fit)} ST5 rows.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, IndexError, ET.ParseError, zipfile.BadZipFile) as error:
        print(f"FAIL2. {error}. Check source versions and permissions, then retry in a new directory.", file=sys.stderr)
        sys.exit(2)
