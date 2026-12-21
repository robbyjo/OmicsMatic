# SPDX-License-Identifier: GPL-3.0-or-later
"""Check SMR/HEIDI screening against eight versioned public study workbooks."""

from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
from pathlib import Path
import subprocess
from urllib.request import urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
BOOKS = {
    "P072": (PMC + "PMC10786718.1/41588_2023_1584_MOESM4_ESM.xlsx", 1373316,
             "5fab8e371bca73367f6cbfb850f310ae812639a4a618ffac6921d832871ea18b"),
    "P107": (PMC + "PMC13649558.1/41588_2026_2713_MOESM4_ESM.xlsx", 508197,
             "7d398726e5627538ce89f4165de166114b6fda7073c10d294a5a3313fb32a1d3"),
    "P150": (PMC + "PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx", 4480900,
             "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506"),
    "P169": (PMC + "PMC11525171.1/41588_2024_1900_MOESM4_ESM.xlsx", 2106687,
             "47517ece44bcb4c055e07716d3db323935a22f75420b495ed44bb7f37c6a2602"),
    "P183": (PMC + "PMC12824624.1/mmc2.xlsx", 952108,
             "eaf581e1bedb4e451610a9d96a235564b80e2b92d73e47f98589b06a9d033e70"),
    "P189": (PMC + "PMC11639085.1/mmc2.xlsx", 118654,
             "51cc270270192a0c9258e257f449caaf194ab34857a7f7ebec0573eaba0f8b56"),
    "P203": (PMC + "PMC11568756.1/mmc2.xlsx", 607984,
             "07941f3c544cce9ed37f70ca9377e9521f4d13226135c53eb052b7377d8c9904"),
    "R030": (PMC + "PMC11179420.1/mmc2.xlsx", 3693816,
             "277ff7c2617681808cbdea014c4879f479b06509b9e8353c99877c16d1d308ec"),
}
HEADER = "ID FAMILY PROBE GENE P_SMR P_MULTI P_HEIDI NSNP TESTS ADJUSTED P_EMPIRICAL".split()
# Workbook position, exact sheet name, row limits, profile, label suffix,
# expected (included, excluded, skipped, SMR pass, HEIDI pass).
SHEETS = {
    "P072": [(12, "Supplementary Table 12 - SMR re", 2, 75, "p072", "S12", (73, 0, 1, 74, 73))],
    "P107": [(21, "Supp Table 20 SMR", 6, 27, "p107", "S20", (7, 15, 0, 11, 18))],
    "P150": [(32, "ST.31", 4, 236, "p150", "S31", (59, 0, 174, 233, 59)),
             (33, "ST.32", 4, 21, "p150", "S32", (17, 0, 1, 18, 17))],
    "P169": [(6, "ST5 - SMR", 5, 113, "p169", "S5_normal", (94, 15, 0, 97, 104)),
             (6, "ST5 - SMR", 5, 113, "p169", "S5_tcga", (14, 9, 86, 23, 14))],
    "P183": [(7, "Table S6", 3, 12, "p183-single", "S6_single", (0, 0, 10, 0, 10)),
             (7, "Table S6", 3, 12, "p183-multi", "S6_multi", (0, 0, 10, 0, 10))],
    "P189": [(11, "Table S10", 4, 68, "p189", "S10", (21, 44, 0, 21, 63))],
    "P203": [(12, "Table S11", 3, 9, "p203", "S11", (0, 6, 1, 0, 0))],
    "R030": [(5, "Table S5", 6, 81, "r030-methods", "S5_methods", (0, 76, 0, 0, 0)),
             (5, "Table S5", 6, 81, "r030-sensitivity", "S5_sensitivity", (0, 0, 76, 0, 76))],
}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _headers(study, position):
    return {
        "P072": {1: dict(A="SOURCE_OMIC", B="probeID", E="Gene Name", V="p_SMR", W="p_SMR_multi",
                         X="p_HEIDI", Y="nsnp_HEIDI", Z="p_SMR_multi_FDR")},
        "P107": {5: dict(B="probeID", D="Gene", T="p_SMR", U="p_SMR_multi", V="p_HEIDI",
                         W="Significant and passes HEIDI", X="model", Y="Brain_Region", Z="nsnp_HEIDI")},
        "P150": {3: dict(A="Tissue", B="Cohort", C="N total gene" if position == 32 else "N genes tested",
                         D="probeID", F="Gene", V="p_SMR", W="p_HEIDI", X="nsnp_HEIDI")},
        "P169": {4: dict(A="Gene", B="gwas_snp", N="p_SMR.normal", O="p_SMR_corrected.normal",
                         P="p_HEIDI.normal", Z="p_SMR.tcga", AA="p_SMR_corrected.tcga", AB="p_HEIDI.tcga")},
        "P183": {2: dict(A="trait_name", B="probeID", T="p_SMR", U="p_SMR_multi", V="p_HEIDI",
                         W="nsnp_HEIDI", X="circRNA parental gene")},
        "P189": {2: dict(B="Probe ID", C="Gene", F="SMR", J="HEIDI"),
                 3: dict(H="P value", J="P value", K="N instrument")},
        "P203": {2: dict(A="population", B="type", C="probeID", E="Gene",
                         U="p_SMR", V="p_HEIDI", W="nsnp_HEIDI")},
        "R030": {4: dict(A="eQTL panel", B="Gene", C="Probe", V="Summary staitsics SMR", Y="HEIDI"),
                 5: dict(C="ID", X="P-value", Y="P-value")},
    }[study]


def _text(node):
    return "".join(t.text or "" for t in node.findall(".//{*}t"))


def _strings(book):
    if "xl/sharedStrings.xml" in book.namelist():
        with book.open("xl/sharedStrings.xml") as stream:
            for _, node in ET.iterparse(stream):
                if node.tag.endswith("}si"):
                    yield _text(node)
                    node.clear()


def _rows(book, strings, position, columns):
    with book.open(f"xl/worksheets/sheet{position}.xml") as stream:
        for _, node in ET.iterparse(stream):
            if not node.tag.endswith("}row"):
                continue
            cells = {}
            for c in node.findall("{*}c"):
                col = c.get("r").rstrip("0123456789")
                if col in columns:
                    v = _text(c) if c.get("t") == "inlineStr" else c.findtext("{*}v")
                    if v is not None:
                        cells[col] = strings[int(v)] if c.get("t") == "s" else v
            yield int(node.get("r")), cells
            node.clear()


def _integer(text):
    if text == "NA":
        return text
    value = Decimal(text)
    _require(value > 0 and value == int(value), f"Invalid count {text}")
    return str(int(value))


def _record(study, label, n, row):
    """Keep each published row, including missing tests and uncorrected P values."""
    family, probe, gene, p = "NA", "NA", "NA", "NA"
    multi = h = count = tests = adjusted = "NA"
    if study == "P072":
        family, probe, gene = row["A"], row["B"], row["E"]
        p, multi, h, count, adjusted = (row[c] for c in "VWXYZ")
    elif study == "P107":
        family, probe, gene = row["X"] + "|" + row["Y"], row["B"], row["D"]
        p, multi, h, count = (row[c] for c in "TUVZ")
    elif study == "P150":
        family, probe, gene = row["A"] + "|" + row["B"], row["D"], row["F"]
        p, h, count, tests = (row[c] for c in "VWXC")
    elif study == "P169":
        # The table names genes but supplies no probe IDs. Its notes disagree
        # about the correction method, so use the published adjusted column.
        family, gene = row["B"], row["A"]
        cols = ("N", "O", "P") if label.endswith("_normal") else ("Z", "AA", "AB")
        p, adjusted, h = (row[c] for c in cols)
    elif study == "P183":
        family, probe, gene = row["A"], row["B"], row["X"]
        p, multi, h, count = (row[c] for c in "TUVW")
    elif study == "P189":
        family, probe, gene = "PCOS", row["B"], row["C"]
        p, h, count = (row[c] for c in "HJK")
    elif study == "P203":
        family, probe, gene = row["A"] + "|" + row["B"], row["C"], row["E"]
        p, h, count = (row[c] for c in "UVW")
    elif study == "R030":
        family, gene, probe, p, h = (row[c] for c in "ABCXY")
    else:
        raise ValueError(f"Unknown paper {study}")
    return [f"{label}_{n}", family, probe, gene, p, multi, h,
            _integer(count), _integer(tests), adjusted, "NA"]


def _test(text, predicate):
    if text == "NA":
        return "MISSING"
    return "PASS" if predicate(Decimal(text)) else "FAIL"


def _expected(profile, record):
    p, multi, h, count, tests, adjusted, _ = record[4:]
    limit = Decimal(".05")
    size = "UNUSED"
    if profile in ("p072", "p169"):
        smr = _test(adjusted, lambda x: x < limit)
    elif profile == "p107":
        smr = _test(multi, lambda x: x < Decimal("6.12e-6"))
        size = _test(count, lambda x: x > 3)
    elif profile == "p150":
        smr = _test(p, lambda x: x * Decimal(tests) < limit)
    elif profile == "p189":
        smr = _test(p, lambda x: x < limit)
    else:
        # Neither the number of tests nor a valid adjusted P is in these
        # supplements. P203 also lacks a separately identified empirical P.
        smr = "MISSING"
    if profile == "p072":
        heidi = _test(h, lambda x: x >= limit)
    elif profile in ("p107", "p183-single", "p183-multi"):
        heidi = _test(h, lambda x: x > Decimal(".01"))
    elif profile == "r030-methods":
        heidi = _test(h, lambda x: x < limit)
    else:
        heidi = _test(h, lambda x: x > limit)
    checks = [smr, heidi, size]
    decision = "EXCLUDE" if "FAIL" in checks else "SKIP" if "MISSING" in checks else "INCLUDE"
    return [*checks, decision]


def _prepare(book, strings, study, spec):
    pos, _, first, last, profile, suffix, inventory = spec
    label = study + "_" + suffix
    headers = _headers(study, pos)
    columns = set().union(*headers.values())
    records, expected = {}, {}
    flags = 0
    for n, row in _rows(book, strings, pos, columns):
        if n in headers:
            _require(row.items() >= headers.pop(n).items(), f"{label} wrong header at {n}")
        if not first <= n <= last:
            continue
        _require(n == first + len(records), f"{label} missing or repeated row at {n}")
        record = _record(study, label, n, row)
        checks = _expected(profile, record)
        if study == "P107":
            _require(row["W"] == ("T" if checks[-1] == "INCLUDE" else "F"),
                     f"{label} decision differs from author flag at row {n}")
            flags += 1
        records[record[0]] = record
        expected[record[0]] = checks
    _require(not headers and len(records) == last - first + 1, f"{label} incomplete source")
    decisions = Counter(v[-1] for v in expected.values())
    counts = (decisions["INCLUDE"], decisions["EXCLUDE"], decisions["SKIP"],
              sum(v[0] == "PASS" for v in expected.values()), sum(v[1] == "PASS" for v in expected.values()))
    _require(counts == inventory, f"{label} observed {counts} instead of {inventory}")
    summary = dict(rows=len(records), included=counts[0], excluded=counts[1], skipped=counts[2],
                   smr_pass=counts[3], heidi_pass=counts[4], author_flags_checked=flags)
    if study == "R030":
        rows = list(records.values())
        panels = dict(Counter(r[1] for r in rows))
        blood = {r[3] for r in rows if r[1] == "eQTLgen"}
        brain = {r[3] for r in rows if r[1] != "eQTLgen"}
        _require(panels == {"eQTLgen": 27, "GTEx brain": 13, "CMC": 17, "ROSMAP": 19}
                 and (len(blood), len(brain), len(brain | blood)) == (27, 43, 65), f"{label} inventory")
        summary.update(panels=panels, distinct_genes=len(brain | blood),
                       blood_genes=len(blood), brain_genes=len(brain))
    if study == "P169":
        hits = [r for k, r in records.items() if expected[k][-1] == "INCLUDE"]
        pairs = len({r[3] for r in hits}), len({r[1] for r in hits})
        _require(pairs == ((94, 54) if suffix.endswith("_normal") else (14, 12)), f"{label} genes/loci")
        summary.update(selected_genes=pairs[0], selected_loci=pairs[1])
    return label, records, expected, summary


def _check(cmd, root, profile, label, records, expected, summary):
    data = root / (label + ".tsv")
    dest = root / label
    with data.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(records.values())
    subprocess.run([*cmd, "--summary", data, "--profile", profile, "--out", dest], check=True)
    ledger = dest / "eligibility.tsv"
    with ledger.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        _require(next(reader)[:9] == HEADER[:4] + ["SMR", "HEIDI", "COUNT", "Decision", "Reasons"],
                 f"{label} ledger header")
        remaining = expected.copy()
        for row in reader:
            _require(len(row) >= 9 and row[8] and remaining.pop(row[0], None) == row[4:8]
                     and records[row[0]][:4] == row[:4], f"{label} unexpected ledger row {row[:9]}")
        _require(not remaining, f"{label} missing decisions")
    with (dest / "selected.tsv").open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        _require(next(reader) == HEADER, f"{label} selected header")
        selected = [r[0] for r in reader]
        _require(len(selected) == summary["included"]
                 and set(selected) == {k for k, v in expected.items() if v[-1] == "INCLUDE"},
                 f"{label} selected IDs")
    if summary["skipped"]:
        _require((dest / "WARNINGS.md").stat().st_size > 0, f"{label} missing warning")
    summary["ledger_sha256"] = hashlib.sha256(ledger.read_bytes()).hexdigest()
    return summary


def _tables():
    for study, (url, size, digest) in BOOKS.items():
        with urlopen(url, timeout=120) as response:
            raw = response.read(size + 1)
        _require(len(raw) == size and hashlib.sha256(raw).hexdigest() == digest,
                 f"{study} workbook length or SHA-256 changed")
        with ZipFile(io.BytesIO(raw)) as book:
            names = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
            strings = list(_strings(book))
            for spec in SHEETS[study]:
                _require(names[spec[0] - 1].get("name") == spec[1], f"{study} unexpected sheet order")
                yield spec[4], _prepare(book, strings, study, spec)


def validate(cmd, root):
    """Check 809 screening decisions, including alternate rules on the same rows."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    results = {}
    for profile, table in _tables():
        results[table[0]] = _check(cmd, root, profile, *table)
    return results
