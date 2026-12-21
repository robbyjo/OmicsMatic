# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the calibration arithmetic only, using published intercepts on synthetic targets.

Neither policy is attributed to the papers. Workbook locations identify rows, not people.
"""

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
    "P120": (PMC + "PMC12695664.1/41588_2025_2410_MOESM4_ESM.xlsx", 1918561,
             "4a7f5045747e35b26b223ad3dc6de93d0453967ce109409948ee5200549e5008"),
    "R033": (PMC + "PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx", 985012,
             "dffba13427f9cec18291211e1667d13150425839451e1a64abe0a240889a26b9"),
}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _book(study):
    url, size, expected = BOOKS[study]
    with urlopen(url, timeout=120) as response:
        raw = response.read(size + 1)
    _require(len(raw) == size and hashlib.sha256(raw).hexdigest() == expected,
             f"{study} workbook size or checksum changed")
    return ZipFile(io.BytesIO(raw))


def _rows(book, position):
    strings = ["".join(t.text or "" for t in item.iterfind(".//{*}t"))
               for item in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("{*}si")]
    with book.open(f"xl/worksheets/sheet{position}.xml") as stream:
        for _, node in ET.iterparse(stream):
            if node.tag.endswith("}row"):
                cells = {}
                for cell in node.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value is not None:
                        col = cell.get("r").rstrip("0123456789")
                        cells[col] = strings[int(value)] if cell.get("t") == "s" else value
                yield int(node.get("r")), cells
                node.clear()



def _factors(study):
    if study == "P120":
        sheet, first, last, column = 1, 3, 17, "D"
        headings = {2: {"B": "Dataset", "C": "Lambda", "D": "LDSC-intercept",
                        "E": "Intercept standard error"}}
        expected = (12, 1, 1, 13, 0)
    else:
        sheet, first, last, column = 3, 5, 140, "V"
        headings = {3: {"A": "Study acronym", "B": "Ancestry group", "Q": "Association analysis"},
                    4: {"U": "Genomic control", "V": "LDSC intercept"}}
        expected = (85, 83, 3, 50, 0)
    with _book(study) as book:
        tabs = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        _require(tabs[sheet - 1].get("name") == f"ST{sheet}", f"{study} tab changed")
        rows = dict(_rows(book, sheet))
    for number, labels in headings.items():
        for col, label in labels.items():
            _require(rows[number].get(col) == label, f"{study} header {col}{number} changed")
    factors = {}
    for i in range(first, last + 1):
        value = rows[i].get(column, "NA").strip()
        factor = None if value in ("", "NA") else Decimal(value)
        _require(factor is None or (factor.is_finite() and factor > 0), f"{study} invalid {column}{i}")
        factors[i] = factor
    values = [v for v in factors.values() if v is not None]
    inventory = (len(set(values)), sum(v < 1 for v in values), sum(v == 1 for v in values),
                 sum(v > 1 for v in values), len(factors) - len(values))
    _require(inventory == expected, f"{study} unexpected intercept inventory {inventory}")
    return factors, dict(sheet=f"ST{sheet}", cells=f"{column}{first}:{column}{last}",
                         rows=len(factors), distinct=inventory[0], below_one=inventory[1],
                         equal_one=inventory[2], above_one=inventory[3], missing=inventory[4],
                         sha256=BOOKS[study][2])


def _prepare():
    models, targets, applied, sources = [], [], {}, {}
    for study in BOOKS:
        factors, sources[study] = _factors(study)
        for row, intercept in factors.items():
            # Both policies see the same two independent test inputs for this row.
            beta = (-1 if row % 2 else 1) * (row + 16) / 256
            se = (row % 7 + 4) / 64
            chi = (row + 5) / 4
            for suffix, policy in (("a", "as-estimated"), ("b", "inflate-only")):
                key = f"{study}_{row}{suffix}"
                raw = "NA" if intercept is None else str(intercept)
                models.append([key, policy, raw, "NA", "NA", "NA", 1])
                applied[key] = (None if intercept is None else
                                float(intercept if policy == "as-estimated" else max(1, intercept)))
                targets.append([key, "effect", beta, se, "NA"])
                targets.append([key, "chi", "NA", "NA", chi])
    return models, targets, applied, sources


def _write(path, header, data):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)


def _compare(stream, targets, applied):
    reader = csv.DictReader(stream, delimiter="\t")
    required = ("ANALYSIS MARKER BETA SE CHI2 ADJUSTED_BETA ADJUSTED_SE ADJUSTED_CHI2 "
                "P NEG_LOG10_P Status").split()
    fields = reader.fieldnames
    _require(fields and len(set(fields)) == len(fields) and set(required) <= set(fields),
             "Missing or duplicate adjusted.tsv columns")
    remaining = {(key, marker): (beta, se, chi) for key, marker, beta, se, chi in targets}
    for record in reader:
        _require(None not in record and None not in record.values(), f"Malformed row {reader.line_num}")
        pair = record["ANALYSIS"], record["MARKER"]
        _require(pair in remaining, f"Unexpected or duplicate target {pair}")
        beta, se, chi = remaining.pop(pair)
        factor = applied[pair[0]]
        status = "SKIP" if factor is None else "OK"
        _require(record["Status"] == status, f"{pair} expected {status}, got {record['Status']}")
        if beta != "NA":
            chi = (beta / se)**2
        values = dict(BETA=beta, SE=se, CHI2=chi, ADJUSTED_BETA="NA", ADJUSTED_SE="NA",
                      ADJUSTED_CHI2="NA", P="NA", NEG_LOG10_P="NA")
        if factor is not None:
            adjusted = chi / factor
            p = math.erfc(math.sqrt(adjusted / 2))
            values.update(ADJUSTED_CHI2=adjusted, P=p, NEG_LOG10_P=-math.log10(p))
            if beta != "NA":
                values.update(ADJUSTED_BETA=beta, ADJUSTED_SE=se * math.sqrt(factor))
        for field, expected in values.items():
            actual = record[field]
            # Relative tolerance only, including the smallest probabilities.
            matches = (actual == "NA" if expected == "NA" else
                       math.isclose(float(actual), expected, rel_tol=2e-11))
            _require(matches, f"{pair} {field} expected {expected}, observed {actual}")
    _require(not remaining, f"{len(remaining)} missing calibrated targets")


def validate(cmd, root):
    """Check both policies and both target forms in one CLI invocation."""
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    models, targets, applied, sources = _prepare()
    model, target, dest = root / "models.tsv", root / "target.tsv", root / "result"
    _write(model, "ANALYSIS POLICY INTERCEPT REFERENCE_VARIANTS BLOCKS TWO_STEP SCALE", models)
    _write(target, "ANALYSIS MARKER BETA SE CHI2", targets)
    subprocess.run([*cmd, "--models", model, "--input", target, "--out", dest], check=True)
    adjusted = dest / "adjusted.tsv"
    with adjusted.open(encoding="utf-8", newline="") as stream:
        _compare(stream, targets, applied)
    skipped = sum(applied[t[0]] is None for t in targets)
    return dict(sources=sources, models=len(models), as_estimated=len(models)//2,
                inflate_only=len(models)//2, targets=len(targets), beta_se=len(models),
                chi_only=len(models), ok=len(targets)-skipped, skipped=skipped,
                inputs={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (model, target)},
                outputs={adjusted.name: hashlib.sha256(adjusted.read_bytes()).hexdigest()})
