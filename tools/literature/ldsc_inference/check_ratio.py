# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the P140 ratio tests using reported dependent model estimates and SEs.

The authors' R script calls p.adjust separately on each scalar. The pooled
Benjamini-Hochberg calculation here is a sensitivity check. The workbook
contains no fitted sampling covariance matrix for reconstructing the ratios.
"""

import csv
import hashlib
import io
import math
from pathlib import Path
import subprocess
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile


BOOK = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12695639.1/41588_2025_2391_MOESM4_ESM.xlsx",
        179995, "3cf2a733d24e4cc5a7a7c182fb98e41d6c855bdbfe480bd1cc8277e7ebf40929")
ARCHIVE = ("https://zenodo.org/records/15584414/files/Fields_genetics-main-030625.zip?download=1",
           53895, "5fa4f2fb67842485c911aa96a42c8a97a8efbdd1a469969fce8b9e8a93ae94ae")
SCRIPT = ("Fields_genetics-main-030625/meta/7_h2_geo_par_control.R",
          7709, "f65781304e7889f7f7bc4d86a0e6b54df2892b0c744632428cb9f81b510a0bab")
# Translate Table 16 field names to the identifiers in Table 17 and the R script.
FIELDS = {
    "Agriculture, forestry, fisheries and veterinary": "agri",
    "Arts and humanities": "arts",
    "Business, administration and law": "business",
    "Education": "edu",
    "Engineering, manufacturing and construction": "engineering",
    "Health and welfare": "health",
    "Information and Communication Technologies (ICTs)": "ict",
    "Natural sciences, mathematics and statistics": "natural_sci",
    "Services": "services",
    "Social sciences, journalism and information": "social",
}
CONTROLS = {"Birthplace": "komm", "Birthplace and parent fields": "komm_par"}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _sha(raw):
    return hashlib.sha256(raw).hexdigest()


def _source(spec):
    url, size, expected = spec
    with urlopen(url, timeout=120) as stream:
        data = stream.read(size + 1)
    _require(len(data) == size and _sha(data) == expected, f"P140 source changed at {url}")
    return ZipFile(io.BytesIO(data))


def _table(book, number, title, header, count):
    tabs = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
    _require(tabs[number - 1].get("name") == title, f"P140 table {number} moved")
    strings = ["".join(t.text or "" for t in item.findall(".//{*}t"))
               for item in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("{*}si")]
    sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
    table = {}
    for row in sheet.findall(".//{*}row"):
        i = int(row.get("r"))
        cells = {}
        for cell in row.findall("{*}c"):
            raw = cell.findtext("{*}v")
            if raw is not None:
                cells[cell.get("r")] = strings[int(raw)] if cell.get("t") == "s" else raw
        if i >= 3 and cells:
            table[i] = tuple(cells[f"{chr(65 + j)}{i}"] for j in range(len(header)))
    _require(table.pop(3) == header and set(table) == set(range(4, count+4)),
             f"P140 table {number} header or row count")
    return table


def _p(ratio, se):
    return math.erfc(abs(1 - ratio) / (math.sqrt(2) * se))


def _bh(values):
    # Exact BH definition on a complete family. Include all tied ranks.
    n = len(values)
    return [min(n*q / sum(x <= q for x in values) for q in values if q >= p) for p in values]


def _prepare():
    with _source(ARCHIVE) as z:
        script = z.read(SCRIPT[0])
        _require(len(script) == SCRIPT[1] and _sha(script) == SCRIPT[2], "P140 ratio script changed")
    with _source(BOOK) as book:
        h2 = _table(book, 16, " Supplementary Table 16 GeoPar",
                    ("Covariates", "Field", "SNP_h2", "SE"), 60)
        ratios = _table(book, 17, " Supplementary Table 17 GeoParP",
                        ("field", "controls", "h2 ratio estimate", "se", "p", "ratio_p_fdr"), 20)

    # Only the three MoBa series without education adjustment enter this comparison.
    marginal = {(FIELDS[field], control): float(h)
                for control, field, h, _ in h2.values() if control in ("NA", *CONTROLS)}
    _require(len(marginal) == 30, "P140 Table 16 control series changed")
    tests, unmatched, errors = {}, [], []
    for row, (field, control, est, se, p, q) in ratios.items():
        key = f"{field}_{CONTROLS[control]}"
        r, s, raw, adjusted = map(float, (est, se, p, q))
        _require(key not in tests and s > 0 and raw == adjusted, f"Table 17 row {row} scalar FDR")
        # The spreadsheet prints seven decimals for estimates and SEs, eight for P.
        bounds = [_p(r+dr, s+ds) for dr in (-5e-8, 5e-8) for ds in (-5e-8, 5e-8)]
        _require(min(bounds)-5e-9 <= raw <= max(bounds)+5e-9, f"Table 17 row {row} P")
        errors.append(abs(_p(r, s) - raw))
        tests[key] = (r, s, raw)
        # Compare rounding intervals only. Never impute joint SEs from marginal SEs.
        a, d = marginal[field, control], marginal[field, "NA"]
        low, high = (a-5e-5)/(d+5e-5), (a+5e-5)/(d-5e-5)
        if r+5e-8 < low or r-5e-8 > high:
            unmatched.append(row)

    _require(unmatched == [6, 7, 12, 14, 15, 18, 19], "P140 marginal ratio comparison")
    hits = [k for k, (_, _, p) in tests.items() if p < .05]
    pooled = _bh([p for _, _, p in tests.values()])
    _require(hits == ["social_komm_par"] and math.isclose(min(pooled), .5429801, abs_tol=1e-12),
             "P140 unexpected scalar or pooled threshold")
    summary = dict(rows=len(tests), scalar_matches=len(tests), included=len(hits),
                   excluded=len(tests)-len(hits), included_ids=hits, max_abs_p_error=max(errors),
                   bh20_included=sum(p < .05 for p in pooled), bh20_min=min(pooled),
                   table16_rows_checked=len(marginal), unmatched_table17_rows=unmatched,
                   workbook_sha256=BOOK[2], archive_sha256=ARCHIVE[2], script_sha256=SCRIPT[2])
    return tests, summary


def _compare(stream, tests):
    reader = csv.DictReader(stream, delimiter="\t")
    required = "ID FAMILY RATIO SE Z P NEG_LOG10_P ADJUSTED SOURCE Decision Reason".split()
    names = reader.fieldnames
    _require(names and len(set(names)) == len(names) and set(required) <= set(names),
             "P140 missing or duplicate output columns")
    remaining = dict(tests)
    for row in reader:
        key = row["ID"]
        _require(key in remaining and None not in row and None not in row.values(),
                 f"Unexpected or duplicate P140 row at line {reader.line_num}")
        r, s, reported = remaining.pop(key)
        p = _p(r, s)
        decision = "INCLUDE" if reported < .05 else "EXCLUDE"
        _require(row["FAMILY"] == "all" and row["Decision"] == decision,
                 f"{key} expected {decision} in family all")
        for name, expected in dict(RATIO=r, SE=s, Z=(1-r)/s, P=p, NEG_LOG10_P=-math.log10(p),
                                   ADJUSTED=p).items():
            _require(math.isclose(float(row[name]), expected, rel_tol=2e-11, abs_tol=2e-14),
                     f"{key} {name} expected {expected}, found {row[name]}")
    _require(not remaining, f"Missing P140 tests {sorted(remaining)}")


def validate(cmd, root):
    """Run the P140 reporting profile on the 20 published model ratios."""
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    table, dest = root / "input.tsv", root / "result"
    tests, summary = _prepare()
    with table.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["ID", "FAMILY", "RATIO", "SE"])
        for key, (ratio, se, _) in tests.items():
            writer.writerow([key, "all", ratio, se])
    subprocess.run([*cmd, "--profile", "p140", "--input", table, "--out", dest], check=True)
    output = dest / "decisions.tsv"
    with output.open(encoding="utf-8", newline="") as stream:
        _compare(stream, tests)
    return dict(**summary, inputs={table.name: _sha(table.read_bytes())},
                outputs={output.name: _sha(output.read_bytes())})
