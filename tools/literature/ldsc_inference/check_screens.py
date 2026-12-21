# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the R040 and P131 screens with published aggregate tables."""

from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
import math
from pathlib import Path
import subprocess
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
BOOKS = {
    "R040": (PMC + "PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx", 3236225,
             "6579f2cc213a01e08d9bba442b79b01a88ce6df42d3e2e424b5ac2e3847d376c"),
    "P131": (PMC + "PMC13553304.1/41588_2026_2735_MOESM4_ESM.xlsx", 736795,
             "b2aae2080cfc9cdbde50f786d41b94e98c6f2bb09b531d75efb10af83a7152f0"),
}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _sheets(study, tabs):
    url, size, expected = BOOKS[study]
    with urlopen(url, timeout=120) as response:
        raw = response.read(size + 1)
    _require(len(raw) == size and hashlib.sha256(raw).hexdigest() == expected,
             f"{study} workbook size or checksum changed")
    result = {}
    with ZipFile(io.BytesIO(raw)) as book:
        strings = ["".join(t.text or "" for t in item.iterfind(".//{*}t"))
                   for item in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("{*}si")]
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        for pos, tab in tabs.items():
            _require(sheets[pos-1].get("name") == tab, f"{study} tab changed")
            rows = {}
            with book.open(f"xl/worksheets/sheet{pos}.xml") as stream:
                for _, row in ET.iterparse(stream):
                    if not row.tag.endswith("}row"):
                        continue
                    cells = {}
                    for cell in row.findall("{*}c"):
                        v = cell.findtext("{*}v")
                        if v is not None:
                            col = cell.get("r").rstrip("0123456789")
                            cells[col] = (strings[int(v)] if cell.get("t") == "s" else v).strip()
                    if cells:
                        rows[int(row.get("r"))] = cells
                    row.clear()
            result[tab] = rows
    return result


def _close(key, row, **expected):
    for name, value in expected.items():
        _require(math.isclose(float(row[name]), float(value), rel_tol=2e-11, abs_tol=0),
                 f"{key} expected {name}={value}, observed {row[name]}")


def _tail(z, rg):
    return math.erfc(abs(z) / math.sqrt(2)) if rg else math.erfc(z / math.sqrt(2)) / 2


def _rounding(cells, rg):
    # The signed estimate, SE and P in S21/S22 are displayed independently.
    # A match means the two rounding intervals intersect, not full-precision equality.
    def bounds(s):
        x = Decimal(s)
        half = Decimal("0.5").scaleb(x.as_tuple().exponent)
        return float(x - half), float(x + half)

    e, se, p = (bounds(cells[k]) for k in "EFG")
    _require(se[0] > 0, "SE interval reaches zero")
    tails = [_tail(x/y, rg) for x in e for y in se]
    if rg and e[0] <= 0 <= e[1]:
        tails.append(1.)
    if min(tails) <= p[1] and max(tails) >= p[0]:
        return True
    # Sensitivity only. Never change an input or a screening decision.
    reported = float(cells["G"])
    _require(rg and min(tails) <= reported + .00005 and max(tails) >= reported - .00005,
             f"Discrepancy beyond four decimal places at {cells}")
    return False


def _r040():
    sheets = _sheets("R040", {22: "TableS21", 23: "TableS22"})
    tests, counts, mismatches = {}, Counter(), []
    out_of_range = 0
    for tab, rows in sheets.items():
        rg = tab == "TableS22"
        _require([rows[3][c] for c in "EFGH"] == ["Rg" if rg else "Estimate", "SE", "P", "FDR"],
                 f"{tab} columns changed")
        _require(set(rows) == {1, 3, *range(4, 53 if rg else 1132)}, f"{tab} rows changed")
        if not rg:
            _require([rows[i]["A"] for i in (4, 98, 192)] == [
                "G×E heritability aggregated across environments",
                "G×E ratio over marginal effect heritability", "Heritability for individual terms"],
                "Unexpected S21 groups")
        for i, cells in rows.items():
            if i < 4:
                continue
            cohort = cells["A" if rg else "B"]
            _require(cohort in ("UKB1", "BBJ1"), f"Unexpected cohort {cohort}")
            group = "correlation" if rg else "aggregate" if i < 98 else "ratio" if i < 192 else "terms"
            test = "rg" if rg else "ratio" if group == "ratio" else "h2"
            # Each row number is an unambiguous link to the authors' table.
            key = f"{tab}_{i}"
            tests[key] = [key, f"{cohort}_{group}", test, *(cells[k] for k in "EFGH")]
            if not _rounding(cells, rg):
                mismatches.append(i)
            out_of_range += int(rg and abs(float(cells["E"])) > 1)
            if Decimal(cells["H"]) < Decimal(".05"):
                category = group
                if group == "terms":
                    category = "marginal" if cells["D"] == "Marginal" else "interaction"
                counts[f"{cohort}_{category}"] += 1
    _require(mismatches == [7, 11, 12, 13, 14, 15, 38, 41] and out_of_range == 11,
             "Unexpected correlation precision or range")
    _require(counts == dict(UKB1_aggregate=7, BBJ1_aggregate=11, UKB1_ratio=5, BBJ1_ratio=11,
                            UKB1_marginal=45, BBJ1_marginal=45, UKB1_interaction=14, BBJ1_interaction=12,
                            UKB1_correlation=20, BBJ1_correlation=29), "Published FDR counts changed")
    inventory = Counter(values[2] for values in tests.values())
    _require(inventory == dict(h2=1034, ratio=94, rg=49), "Unexpected R040 tests")
    return tests, dict(rows=len(tests), **inventory, included=sum(counts.values()),
                       excluded=len(tests)-sum(counts.values()), selected=dict(counts),
                       rg_abs_above_one=out_of_range, displayed_precision_matches=len(tests)-len(mismatches),
                       s22_precision_mismatch_rows=mismatches, four_decimal_sensitivity_matches=len(mismatches),
                       sha256=BOOKS["R040"][2])


def _check_r040(tests, results):
    seen = set()
    for row in results:
        key = row["ID"]
        _require(key in tests and key not in seen, f"Unknown or repeated target {key}")
        seen.add(key)
        _, family, kind, estimate, se, reported, fdr = tests[key]
        _require(row["FAMILY"] == family and row["TEST"] == kind and row["SOURCE"].strip(),
                 f"{key} incorrect family, test or missing source")
        z = float(estimate)/float(se)
        p = _tail(z, kind == "rg")
        _close(key, row, ESTIMATE=estimate, SE=se, REPORTED_P=reported, REPORTED_FDR=fdr, Z=z,
               P=p, NEG_LOG10_P=-math.log10(p), ADJUSTED=fdr)
        # S22 only reports selected rows. No FDR family can be reconstructed from this shortlist.
        decision = "INCLUDE" if Decimal(fdr) < Decimal(".05") else "EXCLUDE"
        _require(row["Decision"] == decision, f"{key} expected {decision}")
    _require(seen == set(tests), "Incomplete R040 results")


def _p131():
    rows = _sheets("P131", {2: "ST1"})["ST1"]
    _require(set(rows) == set(range(1, 32)) and [rows[2][c] for c in "BHKM"] ==
             ["Abbreviations", "hsnp Z", "MDD g_cov P", "Exclusion criteria"], "ST1 changed")
    # Z and covariance P are reported directly. Recalculating from rounded h² or covariance
    # columns could change the selection and would not check the published screen.
    tests = {rows[i]["B"]: [rows[i][c] for c in "BHK"] for i in range(3, 32)}
    _require(len(tests) == 29, "Duplicate P131 abbreviation")
    screens = {}
    for cutoff, n, hits in ((7, 19, 16), (4, 27, 20)):
        above = {key for key, (_, z, _) in tests.items() if Decimal(z) > cutoff}
        selected = {key for key in above if Decimal(tests[key][2])*len(above) < Decimal(".05")}
        _require((len(above), len(selected)) == (n, hits), f"P131 unexpected Z > {cutoff} inventory")
        screens[cutoff] = above, selected
    above, selected = screens[7]
    for i in range(3, 32):
        key = rows[i]["B"]
        label = ("Below hsnp Z threshold" if key not in above else
                 "No significant correlation with MDD" if key not in selected else "NA")
        _require(rows[i]["M"] == label, f"{key} disagrees with published ST1 exclusion")
    added = sorted(screens[4][1] - selected)
    _require(added == ["HD", "IDA", "PAD", "PSV"] and selected <= screens[4][1],
             "P131 sensitivity screen changed")
    summary = dict(rows=len(tests), decisions=len(tests)*2, primary_tests=len(above),
                   primary_included=len(selected), primary_labels_checked=len(tests),
                   sensitivity_tests=len(screens[4][0]), sensitivity_included=len(screens[4][1]),
                   sensitivity_added=added, sha256=BOOKS["P131"][2])
    return tests, screens, summary


def _check_p131(tests, screens, results):
    remaining = {(trait, cutoff) for trait in tests for cutoff in screens}
    for row in results:
        trait, cutoff = row["ID"], float(row["Z_MIN"])
        key = (trait, cutoff)
        _require(key in remaining, f"Unknown or repeated screen {key}")
        remaining.remove(key)
        _, z, p = tests[trait]
        above, selected = screens[cutoff]
        _close(key, row, H2_Z=z, COV_P=p, TESTS=len(above), THRESHOLD=.05/len(above))
        decision = "INCLUDE" if trait in selected else "EXCLUDE"
        _require(row["Decision"] == decision, f"{key} expected {decision}")
    _require(not remaining, f"{len(remaining)} missing P131 decisions")


def _run(cmd, root, profile, fields, extra, tests, summary, compare):
    folder = root / profile
    folder.mkdir(parents=True, exist_ok=False)
    table, dest = folder / "input.tsv", folder / "result"
    with table.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(tests.values())
    args = [*cmd, "--profile", profile]
    if profile == "p131":
        args.extend(["--complete", "true"])
    subprocess.run([*args, "--input", table, "--out", dest], check=True)
    result = dest / "decisions.tsv"
    with result.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = reader.fieldnames
        _require(names and len(names) == len(set(names)) and set((fields+" "+extra).split()) <= set(names),
                 f"{profile} missing or duplicate fields")
        rows = list(reader)
        _require(all(None not in row and None not in row.values() for row in rows), "Malformed decisions.tsv")
        compare(rows)
    return dict(summary, inputs={table.name: hashlib.sha256(table.read_bytes()).hexdigest()},
                outputs={result.name: hashlib.sha256(result.read_bytes()).hexdigest()})


def validate(cmd, root):
    """Run the two study-specific screens. Hash only the deterministic input and decision tables."""
    root = Path(root).resolve()
    r, r_summary = _r040()
    p, screens, p_summary = _p131()
    return dict(r040=_run(cmd, root, "r040", "ID FAMILY TEST ESTIMATE SE REPORTED_P REPORTED_FDR",
                          "Z P NEG_LOG10_P ADJUSTED SOURCE Decision Reason", r, r_summary,
                          lambda rows: _check_r040(r, rows)),
                p131=_run(cmd, root, "p131", "ID H2_Z COV_P", "Z_MIN TESTS THRESHOLD Decision Reason",
                          p, p_summary, lambda rows: _check_p131(p, screens, rows)))
