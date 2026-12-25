#!/usr/bin/env python3
"""Check R024 Table S2 and its consistency with the released whole-blood model.

Requires Python 3.11+ with sqlite3.Connection.deserialize. Uses only the standard
library. Both inputs are public, pinned artifacts. No individual records are read.
"""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import sqlite3
import sys
from urllib.request import Request, urlopen
from xml.etree import ElementTree
from zipfile import ZipFile

TABLE = {
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13087401.1/mmc3.xlsx",
    "bytes": 29_861,
    "sha256": "01b8b515e8f764e0b30ac19588fa258033bd6e21b7183bb8e9f074f6f5055100",
}
MODEL = {
    "url": "https://uchicago.box.com/index.php?rm=box_download_shared_file"
           "&shared_name=w0nzszuvuwcsznvo8x4c15o4hujqrwm7&file_id=f_1698223674379",
    "bytes": 38_535_168,
    "sha256": "70af800f48c0b8086c828ddca7ed89b8c47d11962e8f64e81b536028e3bd45fc",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def artifact(name, pin, path):
    if path is None:
        request = Request(pin["url"], headers={"User-Agent": "OmicsMatic-source-review",
                                               "Accept-Encoding": "identity"})
        with urlopen(request, timeout=90) as response:
            require(response.status == 200, f"Unexpected HTTP response for {name}")
            data = response.read(pin["bytes"] + 1)
    else:
        with path.open("rb") as source:
            data = source.read(pin["bytes"] + 1)
    require(len(data) == pin["bytes"] and hashlib.sha256(data).hexdigest() == pin["sha256"],
            f"{name} size or SHA-256 differs from the published artifact. Check the source version.")
    return data


def read_table(data):
    # Fixed layout of the pinned workbook. Retain cell coordinates so missing
    # cells cannot shift a value to an adjacent statistic.
    with ZipFile(io.BytesIO(data)) as workbook:
        strings = ["".join(item.itertext()) for item in
                   ElementTree.fromstring(workbook.read("xl/sharedStrings.xml"))]
        sheet = ElementTree.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in sheet.findall(".//{*}row")[1:]:
        cells = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            key = cell.get("r").rstrip("0123456789")
            cells[key] = strings[int(value)] if cell.get("t") == "s" else value
        require(set(cells) == set("ABCDEFGHIJKLMNOPQRS"), "Unexpected Table S2 columns")
        rows.append(cells)
    return rows


def check_table(rows):
    require(len(rows) == len({row["A"] for row in rows}) == 110, "Expected 110 distinct traits")
    samples = [int(row["P"]) for row in rows]
    h2 = [float(row["Q"]) for row in rows]
    genes = [int(row["B"]) for row in rows]
    require(min(samples) > 0 and min(genes) > 0, "Invalid N or gene count")
    errors = []
    for row, n, estimate in zip(rows, samples, h2):
        error = abs(float(row["C"]) - n * estimate)
        require(error <= 2e-11, "Table S2 nh2 does not match sample_size * h2")
        errors.append(error)
    return {
        "traits": len(rows), "sample_size_range": [min(samples), max(samples)],
        "genes_range": [min(genes), max(genes)], "h2_range": [min(h2), max(h2)],
        "h2_below_zero": sum(h < 0 for h in h2), "h2_above_one": sum(h > 1 for h in h2),
        "max_abs_nh2_error": max(errors), "abs_tolerance": 2e-11,
    }


def model_summary(data):
    db = sqlite3.connect(":memory:")
    try:
        db.deserialize(data)
        db.execute("PRAGMA query_only = ON")
        db.execute("PRAGMA temp_store = MEMORY")
        genes, distinct = db.execute("SELECT count(*), count(DISTINCT gene) FROM extra").fetchone()
        require(genes == distinct == 7247, "Unexpected whole-blood gene count or duplicated genes")
        phi = [value for value, in db.execute("SELECT phi FROM extra")]
        require(all(value is not None and math.isfinite(value) and value > 0 for value in phi),
                "Expected a positive finite phi for each gene")
        return {"genes": genes, "phi_min": min(phi), "phi_max": max(phi),
                "phi_mean": math.fsum(phi) / genes}
    finally:
        db.close()


def check_bounds(rows, model):
    # The article identifies Table S2 as summaries of Z^2 (see PDF p. 10).
    # Per-gene scaling of Z^2 is 1/(1+N*h2*phi). All Z^2 are nonnegative.
    # Means and empirical quantiles are monotone and homogeneous, so their
    # ratios must also be between the minimum and maximum scale factors.
    full = increased = decreased = pairs = 0
    for row in rows:
        count = int(row["B"])
        require(count <= model["genes"], "A trait has more genes than the model")
        full += count == model["genes"]
        nh2 = float(row["C"])  # Preserve reported estimates outside [0,1].
        denominators = [1 + nh2 * model[key] for key in ("phi_min", "phi_max")]
        require(min(denominators) > 0, "Nonpositive variance denominator")
        low, high = sorted(1 / value for value in denominators)
        ratios = []
        for before, after in zip("DEFGHI", "JKLMNO"):
            raw, corrected = float(row[before]), float(row[after])
            require(math.isfinite(raw) and raw > 0, "Invalid uncalibrated Z^2 summary")
            ratio = corrected / raw
            require(low <= ratio <= high,
                    f"Table S2 columns {before}/{after} violate the model's Z^2 scale bounds")
            ratios.append(ratio)
        pairs += len(ratios)
        increased += min(ratios) > 1
        decreased += max(ratios) < 1
    return {
        "statistic": "Z^2", "calibrated_over_uncalibrated": "1 / (1 + N * h2 * phi) per gene",
        "summary_pairs_within_bounds": pairs, "traits_with_full_gene_count": full,
        "traits_with_all_summaries_increased": increased,
        "traits_with_all_summaries_decreased": decreased,
        "scope": "Necessary consistency check for five quantiles and the mean on matching gene sets. "
                 "Cannot reproduce individual corrections or estimate phi from these summaries.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Read both public sources in memory")
    parser.add_argument("--table", type=Path, help="Local unmodified mmc3.xlsx")
    parser.add_argument("--model", type=Path, help="Local unmodified en_Whole_Blood.db")
    parser.add_argument("--out", type=Path, required=True, help="New JSON receipt, never overwritten")
    args = parser.parse_args()
    if args.download != (args.table is None) or args.download != (args.model is None):
        parser.error("Supply either --download or both --table and --model")
    if args.out.suffix.lower() != ".json" or args.out.exists() or not args.out.parent.is_dir():
        parser.error("--out must be a new .json file in an existing directory")
    require(hasattr(sqlite3.Connection, "deserialize"),
            "Use Python 3.11+ with SQLite deserialization enabled")
    rows = read_table(artifact("mmc3.xlsx", TABLE, args.table))
    table = check_table(rows)
    model = model_summary(artifact("en_Whole_Blood.db", MODEL, args.model))
    receipt = {
        "study": "https://doi.org/10.1016/j.ajhg.2025.12.014",
        "sources": {"mmc3.xlsx": TABLE, "en_Whole_Blood.db": MODEL},
        "table_s2": table, "whole_blood": model, "consistency": check_bounds(rows, model),
    }
    payload = json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False)
    with args.out.open("x", encoding="utf-8", newline="\n") as output:
        output.write(payload + "\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, sqlite3.Error) as exc:
        sys.exit(f"ERROR: R024 check failed. {exc}")
