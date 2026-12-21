# SPDX-License-Identifier: GPL-3.0-or-later
"""Check published post-METAL thresholds against summary rows in official workbooks."""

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
    "P136": (PMC + "PMC11525193.1/41588_2024_1913_MOESM3_ESM.xlsx", 2574035,
             "ed5a3c40749fe997510775f7030b0934dc181fc74dc365cfa9ff7c9ff0823702"),
    "P162": (PMC + "PMC13447099.1/41588_2026_2704_MOESM4_ESM.xlsx", 681872,
             "57ddbd9a9dcfb5a97d47d4e6fb6f26b7eadd1d6c5598572ca3fdcabf6ad4660a"),
    "R034": (PMC + "PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx", 24669233,
             "c33fae880d0ccdf7fea20154cf8168b3e3b0d029e8d39dec621260198736e862"),
}
HEADER = "MARKER COHORTS MAJOR MAX_MAF MAF MAC N LOG10_HET_P".split()
# Workbook sheet position, name, first and last data row, article denominator if applicable,
# inventory (included, excluded, skipped, exact threshold, single contributor).
SHEETS = {
    "P136": [
        (4, "ST4 GWAS Loci BBJ NCGG ToMMo", 4, 4426, None, (4423, 0, 0, 8, 112)),
        (5, "ST5 GWAS Loci BBJ NCGG", 4, 3376, None, (3373, 0, 0, 9, 33)),
    ],
    "P162": [
        (4, "ST3", 8, 162, 48694 + 1044134, (132, 0, 23, 0, 0)),
        (6, "ST5", 7, 145, 42490 + 773420, (118, 0, 21, 0, 0)),
        (8, "ST7", 7, 114, 37850 + 556334, (107, 1, 0, 0, 0)),
        (9, "ST8", 7, 26, 10799 + 487324, (20, 0, 0, 0, 0)),
    ],
    "R034": [
        (4, "TableS4_276_associated_regions", 3, 278, None, (276, 0, 0, 3, 0)),
        (5, "TableS5_all_lead_SNP_assoc", 3, 8797, None, (8795, 0, 0, 7, 0)),
    ],
}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _strings(book):
    with book.open("xl/sharedStrings.xml") as stream:
        for _, node in ET.iterparse(stream):
            if node.tag.endswith("}si"):
                yield "".join(t.text or "" for t in node.findall(".//{*}t"))
                node.clear()


def _rows(book, strings, position, columns):
    with book.open(f"xl/worksheets/sheet{position}.xml") as stream:
        for _, node in ET.iterparse(stream):
            if not node.tag.endswith("}row"):
                continue
            cells = {}
            for c in node.findall("{*}c"):
                col = c.get("r").rstrip("0123456789")
                if col not in columns:
                    continue
                value = c.findtext("{*}v")
                if value is not None:
                    cells[col] = strings[int(value)] if c.get("t") == "s" else value
            yield int(node.get("r")), cells
            node.clear()


def _headers(study, position, first):
    if study == "P136":
        return {2: {"H": "N", "I": "AAF", "R": "Heterogenity"},
                3: {"R": "Direction", "U": "LOGP"}}
    if study == "P162":
        return {first - 1: {"K": "AF1", "N": "P", "O": "I2", "P": "N"}}
    return {2: {"P": "Number of cohorts" if position == 4 else "Number of studies"}}


def _maf(value):
    f = Decimal(value)
    _require(0 <= f <= 1, "Invalid published allele frequency")
    return min(f, 1 - f)


def _classify(study, marker, row, total):
    data = [marker] + ["-"] * 7
    decision = "INCLUDE"
    singleton = False
    if study == "P136":
        direction = row["R"]
        k = sum(c != "?" for c in direction)
        _require(k > 0 and set(direction) <= set("+-?"), f"Invalid cohort directions at {marker}")
        maf = _maf(row["I"])
        # U is negative log10(P). A singleton's printed zero is a placeholder.
        score = Decimal(row["U"])
        singleton = k == 1
        _require(score.is_finite() and score >= 0 and (not singleton or score == 0),
                 f"Unexpected heterogeneity entry at {marker}")
        data[1], data[4], data[7] = k, maf, -score
        limit = Decimal("0.001")
        boundary = maf == limit or score == 6
        if maf < limit or score > 6:
            decision = "EXCLUDE_POST"
    elif study == "P162":
        maf, size = _maf(row["K"]), int(row["P"])
        _require(size > 0, f"Invalid association N at {marker}")
        data[4], data[6] = maf, size
        limit = Decimal("0.01")
        boundary = maf == limit or 4 * size == 3 * total
        if size > total:
            decision = "SKIP"
        elif maf <= limit or 4 * size < 3 * total:
            decision = "EXCLUDE_POST"
    else:
        k = int(row["P"])
        _require(1 <= k <= 33, f"Invalid study count at {marker}")
        data[1] = k
        boundary = k == 7
        if k < 7:
            decision = "EXCLUDE_POST"
    return data, decision, boundary, singleton


def _check(cmd, root, study, book, strings, spec):
    position, name, first, last, total, inventory = spec
    label = study + "_" + (f"S{position}" if study == "R034" else name.split()[0])
    headers = _headers(study, position, first)
    columns = set().union(*headers.values())
    path = root / (label + ".tsv")
    dest = root / label
    expected = {}
    singleton_markers = set()
    boundary = 0
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for n, row in _rows(book, strings, position, columns):
            if n in headers:
                _require(row.items() >= headers.pop(n).items(), f"{label} header row {n}")
            if not first <= n <= last:
                continue
            _require(n == first + len(expected), f"{label} row order or missing row at {n}")
            marker = f"{label}_{n}"
            record, decision, at_limit, singleton = _classify(study, marker, row, total)
            writer.writerow(record)
            expected[marker] = decision
            boundary += at_limit
            if singleton:
                singleton_markers.add(marker)
    _require(not headers and len(expected) == last - first + 1, f"{label} incomplete source")
    d = Counter(expected.values())
    singletons = len(singleton_markers)
    counts = d["INCLUDE"], d["EXCLUDE_POST"], d["SKIP"], boundary, singletons
    _require(counts == inventory, f"{label} source inventory {counts} differs from {inventory}")
    args = [*cmd, "--qc-profile", study.lower(), "--qc-summary", path, "--out", dest]
    if total is not None:
        args.extend(["--total-n", str(total)])
    subprocess.run(args, check=True)
    ledger = dest / "eligibility.tsv"
    with ledger.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        _require(next(reader)[:3] == ["MarkerName", "Decision", "Reasons"], f"{label} ledger header")
        remaining = expected.copy()
        for row in reader:
            _require(len(row) >= 3 and row[2] and remaining.pop(row[0], None) == row[1],
                     f"{label} eligibility mismatch {row[:3]}")
            reasons = row[2].split(",")
            _require(("SINGLE_COHORT" in reasons) == (row[0] in singleton_markers),
                     f"{label} singleton reason mismatch for {row[0]}")
            if row[1] == "SKIP":
                _require("N_EXCEEDS_TOTAL" in reasons, f"{label} missing N warning for {row[0]}")
        _require(not remaining, f"{label} missing decisions")
    with (dest / "downstream.tsv").open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        _require(bool(header), f"{label} missing downstream header")
        rows = list(reader)
        _require(len(rows) == d["INCLUDE"], f"{label} downstream count")
        if header[0] in ("MARKER", "MarkerName"):
            _require({r[0] for r in rows} == {k for k, v in expected.items() if v == "INCLUDE"},
                     f"{label} downstream markers")
    if singletons or d["SKIP"]:
        _require((dest / "WARNINGS.md").stat().st_size > 0, f"{label} missing warning")
    return label, dict(rows=len(expected), included=d["INCLUDE"], excluded=d["EXCLUDE_POST"],
                       skipped=d["SKIP"], boundary=boundary, singletons=singletons,
                       ledger_sha256=hashlib.sha256(ledger.read_bytes()).hexdigest())


def validate(cmd, root):
    """Compare eight published tables with the command's summary eligibility mode."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    results = {}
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
                label, report = _check(cmd, root, study, book, strings, spec)
                results[label] = report
    return results
