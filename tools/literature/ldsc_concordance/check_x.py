# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare x-autosome to R051 Table S3. Preserve published DCR disagreements."""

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


BOOK = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc2.xlsx",
        9811318, "75e71a8148cad8f4c12a68a9a07af6ccc420a0afe1dff92c67dee75baf2f0ad5")
FIELDS = "COHORT TRAIT FX FX_SE FA FA_SE MX MX_SE MA MA_SE F_LDSC F_LDSC_SE M_LDSC M_LDSC_SE".split()
COLUMNS = "B A E F I J O P S T C D M N".split()
DERIVED = dict(zip("X X_SE A A_SE F_XI F_XI_SE M_XI M_XI_SE XI XI_SE DCR_X DCR_X_SE DCR_A DCR_A_SE".split(),
                   "AA AB AE AF K L U V AG AH AI AJ AK AL".split(), strict=True))
TESTS = {"FX": ("G", "H"), "MX": ("Q", "R"), "X": ("AC", "AD"),
         "DIFF_X": ("W", "X"), "DIFF_A": ("Y", "Z")}
COUNTS = {"UKB": [36, 44, 45, 19, 5], "FinnGen": [3, 3, 3, 1, 0]}
COMPARISONS = {"F_LDSC_GENESIS": ("F_LDSC", "FA"), "M_LDSC_GENESIS": ("M_LDSC", "MA"), "A_X": ("A", "X")}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _source():
    with urlopen(BOOK[0], timeout=90) as response:
        raw = response.read()
    _require((len(raw), hashlib.sha256(raw).hexdigest()) == BOOK[1:], "R051 supplementary workbook changed")
    with ZipFile(io.BytesIO(raw)) as z:
        names = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        _require(names[1].get("name") == "Table S3", "R051 sheet changed")
        shared = ["".join(item.itertext()) for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
    rows = {}
    for row in sheet.findall(".//{*}sheetData/{*}row"):
        i = int(row.get("r"))
        values = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is not None:
                values[cell.get("r")[:-len(str(i))]] = shared[int(value)] if cell.get("t") == "s" else value
        if values:
            rows[i] = values
    _require(set(rows) == {1, 3, 4, 5, *range(6, 57)}, "R051 Table S3 row inventory")
    _require([rows[4][c] for c in ("C", "E", "M", "O", "AA", "AI", "AK")] ==
             ["LDSC", "GENESIS", "LDSC", "GENESIS", "GENESIS", "dcr_x", "dcr_a"], "R051 estimators")
    _require([rows[5][c] for c in COLUMNS[2:]] ==
             ["%h2_x", "%h2_x_se", "%h2_a", "%h2_a_se"]*2 + ["%h2_a", "%h2_a_se"]*2, "R051 scale")
    return {i: rows[i] for i in range(6, 57)}


def _derived(r):
    # The equal-weight mean is specific to this study, which used disjoint sex strata.
    for region in ("X", "A"):
        f, m = "F"+region, "M"+region
        r[region] = (r[f]+r[m])/2
        r[region+"_SE"] = math.hypot(r[f+"_SE"], r[m+"_SE"])/2
        r["DIFF_"+region+"_P"] = math.erfc(abs(r[f]-r[m])/math.hypot(r[f+"_SE"], r[m+"_SE"])/math.sqrt(2))
    for group in ("F", "M", ""):
        x = group+"X"
        r[x+"_P"] = math.erfc(abs(r[x]/r[x+"_SE"])/math.sqrt(2))
    for key, x, y in [("F_XI", "FX", "FA"), ("M_XI", "MX", "MA"), ("XI", "X", "A"),
                      ("DCR_X", "MX", "FX"), ("DCR_A", "MA", "FA")]:
        r[key] = r[x]/r[y]
        r[key+"_SE"] = math.hypot(r[x+"_SE"], r[key]*r[y+"_SE"])/r[y]


def _bh(group, test):
    ranked = sorted(group, key=lambda r: r[test+"_P"])
    ps = [r[test+"_P"]*len(group)/i for i, r in enumerate(ranked, 1)]
    for i, row in enumerate(ranked):
        row[test+"_FDR"] = min(1., min(ps[i:]))


def _prepare():
    paper = _source()
    oracle = {}
    for i, values in paper.items():
        key = values["B"], values["A"]
        _require(key not in oracle and key[0] == ("UKB" if i <= 53 else "FinnGen"), f"R051 identity {i}")
        record = dict(zip(FIELDS, (values[c] for c in COLUMNS), strict=True))
        for col in FIELDS[2:]:
            missing = i >= 54 and "LDSC" in col
            _require((record[col] == "NA") == missing, f"Unexpected R051 missingness {i} {col}")
            if not missing:
                record[col] = float(record[col])
        _derived(record)
        oracle[key] = record

    # Never adjust across cohorts or combine the five distinct testing families.
    for cohort, expected in COUNTS.items():
        group = [r for r in oracle.values() if r["COHORT"] == cohort]
        for test, n in zip(TESTS, expected, strict=True):
            _bh(group, test)
            _require(sum(r[test+"_FDR"] < .05 for r in group) == n, f"Unexpected {cohort} {test} discoveries")
    fields = dict(DERIVED)
    for test, (p, q) in TESTS.items():
        fields[test+"_P"] = p
        fields[test+"_FDR"] = q

    # The workbook contains rounded output. Record the two anomalous rows exactly
    # as printed. Matching a different row is a diagnostic, never a reassignment.
    conflicts = []
    worst = 0.
    for i, values in paper.items():
        r = oracle[values["B"], values["A"]]
        for name, cell in fields.items():
            published, computed = float(values[cell]), r[name]
            if name.endswith("_FDR"):
                _require((published < .05) == (computed < .05), f"R051 discovery {cell}{i}")
            if not math.isclose(published, computed, rel_tol=5e-7):
                _require(i in (54, 55) and name.startswith("DCR_"), f"R051 changed at {cell}{i}")
                other = paper[109-i]
                _require(math.isclose(float(other[cell]), computed, rel_tol=1e-13), "DCR mismatch pattern")
                conflicts.append(dict(cell=cell+str(i), trait=values["A"], column=name, published=published,
                                      calculated=computed, matches_other_trait=other["A"]))
            else:
                worst = max(worst, abs(computed-published)/abs(published))
    _require(len(conflicts) == 8 and paper[54]["A"] == "BMI" and paper[55]["A"] == "height",
             "Check FinnGen Table S3 rows 54 and 55")
    return oracle, dict(rows=len(oracle), ukb=48, finngen=3, workbook_sha256=BOOK[2],
                        comparisons=len(oracle)*len(fields), max_relative_error_except_conflicts=worst,
                        discoveries={group: dict(zip(TESTS, counts)) for group, counts in COUNTS.items()},
                        conflicts=conflicts, conflict_count=len(conflicts))


def _read(path, columns):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = reader.fieldnames
        _require(names and set(columns) <= set(names) and len(set(names)) == len(names), f"Columns in {path.name}")
        rows = list(reader)
    _require(all(None not in row and None not in row.values() for row in rows), f"Malformed {path.name}")
    return rows


def _check(key, row, expected):
    for col, target in expected.items():
        correct = (row[col] == target if isinstance(target, str) else
                   math.isclose(float(row[col]), target, rel_tol=2e-10))
        _require(correct, f"{key} {col} expected {target}, observed {row[col]}")


def _verify(dest, oracle):
    pending = oracle.copy()
    for row in _read(dest / "traits.tsv", next(iter(oracle.values()))):
        key = row["COHORT"], row["TRAIT"]
        _require(key in pending, f"Unexpected or duplicate trait {key}")
        _check(key, row, pending.pop(key))
    _require(not pending, f"Missing traits {sorted(pending)}")
    expected = {}
    for family in COUNTS:
        for comparison, (x, y) in COMPARISONS.items():
            pairs = [(v[x], v[y]) for v in oracle.values() if v["COHORT"] == family and v[x] != "NA"]
            r, median = "NA", "NA"
            if pairs:
                r = statistics.correlation(*zip(*pairs))
                median = statistics.median(b/a for a, b in pairs)
            expected[family, comparison] = dict(N=len(pairs), R=r, MEDIAN_RATIO=median)
    result = {}
    for row in _read(dest / "summary.tsv", ["FAMILY", "COMPARISON", "N", "R", "MEDIAN_RATIO"]):
        key = row["FAMILY"], row["COMPARISON"]
        _require(key in expected, f"Unexpected or duplicate summary {key}")
        values = expected.pop(key)
        _check(key, row, values)
        result["/".join(key)] = values
    _require(not expected, f"Missing comparisons {sorted(expected)}")
    return result


def _hashes(paths):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def validate(cmd, root):
    """Test R051 as published, with separate UKB and FinnGen families."""
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    oracle, summary = _prepare()
    table, dest = root / "input.tsv", root / "result"
    with table.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(oracle.values())
    subprocess.run([*cmd, "--profile", "x-autosome", "--input", table, "--complete", "true",
                    "--out", dest], check=True)
    summary["summaries"] = _verify(dest, oracle)
    return dict(**summary, inputs=_hashes([table]), outputs=_hashes([dest/"traits.tsv", dest/"summary.tsv"]))
