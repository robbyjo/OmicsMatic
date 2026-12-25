#!/usr/bin/env python3
# Copyright (C) 2026 JLinAlg contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline audit of the published P125 S10 MR summary table. Requires base R."""
import argparse
from collections import Counter, defaultdict
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile

URL = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12695632.1/"
       "41588_2025_2396_MOESM4_ESM.xlsx")
SIZE = 2868799
SHA = "f95d20495dbc03cf58f9b70cba02ac23e0dbe2e21cca519dd92223dca65976a8"
EGGER = "MR Egger"
SIMEX = "MR-Egger SIMEX"
CORE = {EGGER, "Weighted median", "Inverse variance weighted", "Simple mode", "Weighted mode"}
HEADER = ("exposure outcome method nsnp b se pval Isq_max mean_Fstatistic R2 "
          "Egger_intercept Egger_intercept_se Egger_intercept_pval Q Q_pval").split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    require(path.stat().st_size == SIZE, "Wrong workbook size. Supply the original P125 XLSX.")
    payload = path.read_bytes()
    require(hashlib.sha256(payload).hexdigest() == SHA, "P125 workbook SHA-256 mismatch.")
    with zipfile.ZipFile(io.BytesIO(payload)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(sheets[12].get("name") == "S10 MR", "Unexpected worksheet.")
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                   for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet13.xml"))
    rows = {}
    for row in sheet.findall(".//{*}row"):
        number = int(row.get("r"))
        values = {}
        for cell in row.findall("{*}c"):
            raw = cell.findtext("{*}v")
            if raw is not None:
                values[cell.get("r").rstrip("0123456789")] = (
                    strings[int(raw)] if cell.get("t") == "s" else raw)
        if values and number >= 3:
            rows[number] = values
    require(rows.pop(3) == dict(zip("ABCDEFGHIJKLMNO", HEADER)), "S10 header mismatch.")
    require(list(rows) == list(range(4, 505)), "Unexpected set of S10 data rows.")
    return rows


# Candidate df agreement is a diagnostic only. Never assign a sample size to a SIMEX row.
R_CHECK = r"""
a <- read.delim(commandArgs(trailingOnly=TRUE)[1], header=TRUE)
for (i in seq_len(nrow(a))) {
    t <- abs(a$b[i] / a$se[i])
    p <- 2 * pt(-t, df=a$n[i]-2L)
    candidates <- 2 * pt(-t, df=1:1000)
    differences <- abs(candidates - a$p[i])
    closest <- which.min(differences)
    cat(sprintf("%d\t%.17g\t%d\t%.17g\n", a$row[i], p, closest, differences[closest]))
}
"""


def check_probabilities(rows, nsnp, rscript):
    lines = ["row\tb\tse\tp\tn"]
    for i, r in rows.items():
        if r["C"] in (EGGER, SIMEX):
            n = nsnp[r["A"], r["B"]]
            lines.append("\t".join([str(i), r["E"], r["F"], r["G"], str(n)]))
    with tempfile.TemporaryDirectory(prefix="p125-") as directory:
        data = Path(directory) / "stats.tsv"
        data.write_text("\n".join(lines) + "\n", encoding="ascii")
        script = Path(directory) / "check.R"
        script.write_text(R_CHECK, encoding="ascii")
        proc = subprocess.run([str(rscript), "--vanilla", str(script), str(data)],
                              text=True, stdout=subprocess.PIPE, check=True, timeout=120)
    checks = {}
    for line in proc.stdout.splitlines():
        i, paired_p, closest, delta = line.split("\t")
        checks[int(i)] = (float(paired_p), int(closest), float(delta))
    require(len(checks) == len(lines) - 1, "Incomplete base R comparison.")
    return checks


def audit(rows, rscript):
    groups = defaultdict(dict)
    missing_n = Counter()
    missing_i2 = Counter()
    methods = Counter()
    for i, r in rows.items():
        pair, method = (r["A"], r["B"]), r["C"]
        require(method not in groups[pair], f"Repeated method on row {i}.")
        groups[pair][method] = i
        methods[method] += 1
        if "D" not in r:
            missing_n[method] += 1
        if "H" not in r:
            missing_i2[method] += 1
        require(math.isfinite(float(r["E"])) and float(r["F"]) > 0
                and 0 <= float(r["G"]) <= 1, f"Invalid estimate on row {i}.")
    require(len(groups) == 90 and methods == {**dict.fromkeys(CORE, 90), "MR-PRESSO": 47, SIMEX: 4},
            "Unexpected pair or method counts.")
    require(missing_n == {"MR-PRESSO": 47, SIMEX: 4} and missing_i2 == {"MR-PRESSO": 25},
            "Unexpected missing nsnp or Isq_max fields.")
    nsnp = {}
    for pair, g in groups.items():
        require(CORE <= g.keys(), f"Missing standard method for {pair}.")
        for col in "DHIJKLM":
            require(len({rows[i][col] for i in g.values() if col in rows[i]}) == 1,
                    f"Inconsistent column {col} for {pair}.")
        nsnp[pair] = int(rows[g[EGGER]]["D"])
    checks = check_probabilities(rows, nsnp, rscript)
    bands = {key: {"egger_rows": [], "simex_rows": []} for key in ("below", "between", "above")}
    ordinary_errors, selected, observed = [], [], []
    for pair, g in groups.items():
        i = g[EGGER]
        isq = float(rows[i]["H"])
        require(0 <= isq <= 1 and isq not in (0.6, 0.8), f"Unexpected Isq_max at row {i}.")
        band = "below" if isq < 0.6 else "above" if isq > 0.8 else "between"
        bands[band]["egger_rows"].append(i)
        ordinary_errors.append(abs(checks[i][0] - float(rows[i]["G"])))
        detail = dict(exposure=pair[0], outcome=pair[1], egger_row=i,
                      Isq_max=isq, band=band, simex_row=g.get(SIMEX))
        if band == "between":
            selected.append(detail)
        if SIMEX in g:
            j = g[SIMEX]
            bands[band]["simex_rows"].append(j)
            paired_p, closest, delta = checks[j]
            row = rows[j]
            observed.append(dict(**detail, published_nsnp=None, b=float(row["E"]),
                                 se=float(row["F"]), p=float(row["G"]), paired_df=nsnp[pair]-2,
                                 paired_p=paired_p, closest_df=closest, closest_abs_error=delta))
    for band in bands.values():
        band.update(pairs=len(band["egger_rows"]), simex=len(band["simex_rows"]))
    require([(v["pairs"], v["simex"]) for v in bands.values()] == [(50, 1), (20, 1), (20, 2)],
            "Unexpected Isq_max bands.")
    require(max(ordinary_errors) < 1e-12, "Ordinary MR Egger P-value mismatch.")
    require([(v["simex_row"], v["paired_df"], v["closest_df"]) for v in observed]
            == [(88, 39, 13), (99, 25, 46), (170, 13, 28), (254, 28, 39)]
            and all(v["closest_abs_error"] < 1e-12 and abs(v["paired_p"]-v["p"]) > 1e-4
                    for v in observed), "Unexpected SIMEX degrees of freedom comparison.")
    return dict(paper="P125", doi="10.1038/s41588-025-02396-8", url=URL, sha256=SHA, bytes=SIZE,
                sheet="S10 MR", header_row=3, data_rows=[4, 504], rows=len(rows), pairs=len(groups),
                methods=methods, missing_nsnp=missing_n, missing_Isq_max=missing_i2, bands=bands,
                between_pairs=selected, simex=observed,
                missing_between=sum(v["simex_row"] is None for v in selected),
                outside=sum(v["band"] != "between" for v in observed),
                ordinary_checked=len(ordinary_errors), ordinary_max_abs_error=max(ordinary_errors),
                paired_df_mismatches=len(observed), df_range=[1, 1000], threshold_ties=0,
                notes=[
                    "Conditional check using Isq_max. Its construction and the actual selection statistic remain unverified.",
                    "The methods describe withholding Egger below 0.6 and applying SIMEX between 0.6 and 0.8. "
                    "The supplement includes ordinary estimates for all 50 below 0.6. Only 1 of 20 in-band pairs has a SIMEX row.",
                    "Two-sided Student t probabilities use abs(b/se) with ordinary nsnp minus two for the same ordered pair. "
                    "All four SIMEX rows lack nsnp and disagree with that calculation.",
                    "Closest integer df is a numerical comparison only. No relabeling or sample-size imputation. "
                    "Harmonized instruments and original simulation settings are unavailable in this table."
                ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("workbook", "rscript", "out"):
        parser.add_argument("--" + opt, type=Path, required=True)
    args = parser.parse_args()
    try:
        result = audit(table(args.workbook), args.rscript)
        content = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        with args.out.open("x", encoding="utf-8", newline="\n") as f:
            f.write(content)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        parser.error(f"P125 audit failed. Check the original workbook, Rscript and fresh output path. {exc}")


if __name__ == "__main__":
    main()
