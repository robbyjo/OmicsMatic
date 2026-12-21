# SPDX-License-Identifier: GPL-3.0-or-later
"""R038 checks on published estimates. No individual data or independence assumptions for the Wald test."""

import csv
import hashlib
import io
import math
from pathlib import Path
import statistics
import subprocess
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BOOK = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM3_ESM.xlsx",
        6653720, "36f08d977cb477a62208a1b92dc05cff138e6160ed5bcf1c2274a4e43c5ee3a4")
HEADER = "FAMILY COMPARISON ID X X_SE Y Y_SE REPORTED_P".split()
SHEETS = {5: "ST4-Heritability estimates WGS", 8: "ST7-Gen. and Phen. correlations", 23: "ST22-LDSC_hg38_T2T"}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _workbook():
    with urlopen(BOOK[0], timeout=90) as response:
        data = response.read()
    _require((len(data), _sha(data)) == BOOK[1:], "Verify the R038 workbook version")
    tabs = {}
    with ZipFile(io.BytesIO(data)) as book:
        shared = ["".join(v.itertext()) for v in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        names = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        for pos, title in SHEETS.items():
            _require(names[pos-1].get("name") == title, f"Unexpected R038 sheet {pos}")
            page = ET.fromstring(book.read(f"xl/worksheets/sheet{pos}.xml"))
            rows = {}
            for row in page.findall(".//{*}row"):
                i = int(row.get("r"))
                values = {}
                for c in row.findall("{*}c"):
                    val = c.findtext("{*}v")
                    if val is not None:
                        values[c.get("r")[:-len(str(i))]] = shared[int(val)] if c.get("t") == "s" else val
                if values:
                    rows[i] = values
            tabs[pos] = rows
    return tabs


def _prepare():
    tabs = _workbook()
    rows = []
    four, seven, last = tabs[5], tabs[8], tabs[23]
    _require([four[4][c] for c in "ACDF"] == ["Phenotype", "Significant h2_WGS rare", "Common", "Rare"]
             and sorted(i for i in four if i >= 6) == list(range(6, 47)), "Check R038 Table 4")
    # The 34 selected traits are those with a reported significant rare component.
    for i in range(6, 47):
        v = four[i]
        _require(v["C"] in ("Yes", "No"), f"ST4 C{i}")
        if v["C"] == "Yes":
            rows.append(["R038_ST4", "common_rare_h2", v["A"], v["D"], v["E"], v["F"], v["G"], "NA"])
    _require(len(rows) == 34, "ST4 trait count")
    _require([seven[6][c] for c in "EGI"] == ["Genetic correlation (rg)", "rg for rare variants (rg_rare)",
                                               "rg for common variants (rg_comm)"]
             and "Wald" in seven[6]["M"] and sorted(i for i in seven if i >= 7) == list(range(7, 93)),
             "Check R038 Table 7")
    # Supplementary Note 1 uses magnitude. A positive-only filter would lose 25 of the 86 pairs.
    for i in range(7, 93):
        v = seven[i]
        _require(abs(float(v["E"])) > .2, f"ST7 E{i}")
        rows.append(["R038_ST7", "ldsc_greml_common_rg", v["A"], v["E"], v["F"], v["I"], v["J"], "NA"])
        rows.append(["R038_ST7", "common_rare_rg", v["A"], v["I"], v["J"], v["G"], v["H"], v["M"]])
    _require(sum(float(seven[i]["E"]) < 0 for i in range(7, 93)) == 25
             and sum(float(seven[i]["M"]) < .05 for i in range(7, 93)) == 6, "ST7 sign or reported P")
    _require(last[4]["B"] == "hg38 variants" and last[4]["F"] == "T2T variants"
             and sorted(i for i in last if i >= 7) == list(range(7, 36)), "Check R038 Table 22")
    for i in range(7, 36):
        v = last[i]
        for name, cols in [("hg38_t2t_raw", "BCFGJ"), ("hg38_t2t_corrected", "DEHIK")]:
            x, sx, y, sy, ratio = [v[k] for k in cols]
            _require(math.isclose(float(ratio), float(y)/float(x), rel_tol=2e-13), f"ST22 {name} row {i}")
            rows.append(["R038_ST22", name, v["A"], x, sx, y, sy, "NA"])
    _require(len(rows) == len({tuple(r[:3]) for r in rows}) == 264, "R038 pair inventory")
    return rows


def _pearson_p(r, n):
    # Two-sided null tail I_(1-r^2)((n-2)/2, 1/2), using the positive binomial series.
    x = 1-r*r
    a = (n-2)/2
    term = total = 1/a
    for k in range(1, 10000):
        term *= x * ((k-.5)/k) * ((a+k-1)/(a+k))
        total += term
        if term < total*1e-17:
            return total*math.exp(a*math.log(x)+math.lgamma(a+.5)-math.lgamma(a)-math.lgamma(.5))
    raise ValueError("Correlation tail failed to converge")


def _summary(rows):
    x, y = ([float(r[k]) for r in rows] for k in (3, 5))
    ratio = [b/a for a, b in zip(x, y)]
    diff = [b-a for a, b in zip(x, y)]
    r = statistics.correlation(x, y)
    return dict(N=len(x), SKIPPED=0, R=r, P=_pearson_p(r, len(x)),
                MEAN_DIFFERENCE=statistics.mean(diff), MEDIAN_RATIO=statistics.median(ratio),
                MEAN_RATIO=statistics.mean(ratio), LOWER=sum(d < 0 for d in diff),
                HIGHER=sum(d > 0 for d in diff), EQUAL=diff.count(0))


def _read(path, keys):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        names = reader.fieldnames
        _require(names and len(names) == len(set(names)), f"{path.name} header")
        result = {}
        for row in reader:
            key = tuple(row[k] for k in keys)
            _require(None not in row and None not in row.values() and key not in result, f"Malformed row {key}")
            result[key] = row
    return result


def _check(row, key, expect):
    actual = row[key]
    if isinstance(expect, str):
        ok = actual == expect
    else:
        ok = math.isclose(float(actual), expect, rel_tol=2e-9, abs_tol=0 if key == "P" else 1e-13)
    _require(ok, f"{row['COMPARISON']} {row.get('ID', '')} {key} expected {expect}, found {actual}")


def validate(cmd, root):
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    rows = _prepare()
    table, dest = root / "input.tsv", root / "result"
    with table.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    subprocess.run([*cmd, "--profile", "paired", "--input", table, "--out", dest], check=True)
    pairs = _read(dest / "pairs.tsv", HEADER[:3])
    summary = _read(dest / "summary.tsv", HEADER[:2])
    _require(len(pairs) == len(rows), "Wrong number of R038 pairs")
    groups = {}
    for given in rows:
        row = pairs[tuple(given[:3])]
        groups.setdefault(tuple(given[:2]), []).append(given)
        for key, val in zip(HEADER[3:], given[3:]):
            _check(row, key, "NA" if val == "NA" else float(val))
        x, y, p = float(given[3]), float(given[5]), given[-1]
        _check(row, "DIFFERENCE", y-x)
        _check(row, "RATIO", y/x)
        _check(row, "GAP_GT_0_1", str(abs(y-x) > .1).lower())
        _check(row, "REPORTED_LT_0_05", "NA" if p == "NA" else str(float(p) < .05).lower())
        _check(row, "Status", "OK")
    _require(set(groups) == set(summary), "Unexpected R038 groups")
    stats = {}
    for key, group in groups.items():
        expected = _summary(group)
        for col, val in expected.items():
            _check(summary[key], col, val)
        stats[key[1]] = expected
    return dict(inputs={table.name: _sha(table.read_bytes())},
                outputs={name: _sha((dest / name).read_bytes()) for name in ("pairs.tsv", "summary.tsv")},
                rows=len(rows), comparisons=stats, workbook_sha256=BOOK[2],
                reported_wald_below_0_05=6, negative_ldsc_correlations=25, published_ratios_checked=58)
