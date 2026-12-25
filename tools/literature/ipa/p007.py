# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract and check the two public P007 IPA exports offline.

python p007.py DIR normal.tsv
python p007.py DIR normal.tsv --audit OUTPUTDIR

DIR holds P007-11.xlsx and P007-12.xlsx unchanged from the primary ZIP.
The comparison uses the published BH scores directly. Thresholds here are
diagnostic choices for the software check.
"""
import argparse
from bisect import bisect_left
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile


URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13668659.1/41586_2026_11053_MOESM3_ESM.zip"
# Workbook number: sheet 4 name, caption number, rows, uncompressed bytes, SHA-256.
BOOKS = {
    11: ("IPA", 14, 1122, 2014558, "378d778bbf1ff5e54927223b544f18d8c94dc0859150f61022f68c55dc3c984f"),
    12: ("table_ASE_IPA_raw_output", 15, 1309, 2489029,
         "f157bf68de7a2d20c7622bd14a6d018e2f1713d335f34ee9f672b0eaa0663e20"),
}
INPUT = "contrast pathway neglog10_bh ratio z_score molecules down unchanged up outside".split()
OUTPUT = "contrast pathway rank neglog10_bh bh z_score significant activation overlap total ratio_match ratio counts_match audit".split()
THRESHOLD = -math.log10(0.05)
RATIO_TOL = 0.000500001
CALLS = ("POSITIVE", "NEGATIVE", "SUBTHRESHOLD", "UNAVAILABLE")


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def extract(directory, number):
    sheet, caption, size, length, digest = BOOKS[number]
    data = (directory / f"P007-{number}.xlsx").read_bytes()
    require(len(data) == length and sha(data) == digest, f"Unexpected ST{number} workbook")
    with ZipFile(io.BytesIO(data)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")
        require(sheets[3].get("name") == sheet, "Wrong worksheet")
        strings = ["".join(node.itertext()) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        xml = ET.fromstring(book.read("xl/worksheets/sheet4.xml"))
    cells = {}
    for row in xml.findall("{*}sheetData/{*}row"):
        r = int(row.get("r"))
        values = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is not None:
                # Preserve lexical numeric text and Excel's error token.
                key = cell.get("r").removesuffix(str(r))
                values[key] = strings[int(value)] if cell.get("t") == "s" else value
        if values:
            cells[r] = values
    require(cells[1]["A"].startswith(f"Supplementary Table {caption}"), "Unexpected caption")
    labels = ["Ingenuity Canonical Pathways", "-log(B-H p-value)", "Ratio", "z-score"]
    if number == 11:
        labels.extend(["Downregulated", "No change", "Upregulated", "No overlap with dataset"])
    labels.append("Molecules")
    cols = "ABCDEFGHI"[:len(labels)]
    require([cells[3][c].strip() for c in cols] == labels, "Unexpected IPA columns")
    require(set(cells) == {1, 3, *range(4, size + 4)}, "Unexpected IPA row range")
    records = []
    for r in range(4, size + 4):
        row = cells[r]
        groups = [row[c] for c in "EFGH"] if number == 11 else ["NA"] * 4
        records.append([f"ST{number}", row["A"], row["B"], row["C"], row["D"], row[cols[-1]], *groups])
    require(len({r[1] for r in records}) == size, "Repeated pathway within contrast")
    source = {"url": URL, "member": f"2026-01-02293B-s3/Supplementary Table {number}.xlsx",
              "bytes": length, "sha256": digest, "worksheet": sheet,
              "workbook_number": number, "caption_number": caption, "caption_discrepancy": True}
    return records, source


def read_audit(directory):
    with (directory / "pathways.tsv").open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames == OUTPUT, "Unexpected pathways.tsv columns")
        result = {}
        for row in reader:
            key = row["contrast"], row["pathway"]
            require(key not in result and None not in row and None not in row.values(),
                    f"Duplicate or malformed output at line {reader.line_num}")
            result[key] = row
    return result


def summarize(records, audit):
    negated = sorted(-float(r[2]) for r in records)
    calls = Counter(dict.fromkeys(CALLS, 0))
    hits = calls.copy()
    missing = Counter()
    verified = 0
    for position, (contrast, pathway, score, ratio, z, names, *groups) in enumerate(records, 4):
        where = f"{contrast} row {position}"
        rank = 1 + bisect_left(negated, -float(score))
        bh = 10.0 ** (-float(score))
        significant = float(score) > THRESHOLD
        if z in ("#NUM!", "NaN"):
            missing[z] += 1
            call = "UNAVAILABLE"
        else:
            value = float(z)
            call = "POSITIVE" if value >= 2 else "NEGATIVE" if value <= -2 else "SUBTHRESHOLD"
        calls[call] += 1
        hits[call] += int(significant)
        overlap = len(names.split(","))
        total = ratio_match = "NA"
        if contrast == "ST11":
            counts = [re.fullmatch(r"(\d+)/(\d+) \(\d+%\)", g) for g in groups]
            require(all(counts), f"Invalid count syntax at {where}")
            numerators = [int(m[1]) for m in counts]
            totals = {int(m[2]) for m in counts}
            require(totals == {sum(numerators)} and sum(numerators[:3]) == overlap,
                    f"Inconsistent published counts at {where}")
            total = str(sum(numerators))
            ratio_match = str(abs(overlap / int(total) - float(ratio)) <= RATIO_TOL).lower()
            require(ratio_match == "true", f"Published ratio differs at {where}")
            verified += 1
        if audit is not None:
            actual = audit.pop((contrast, pathway), None)
            require(actual is not None, f"Missing Java result at {where}")
            require(float(actual["neglog10_bh"]) == float(score), f"Score mismatch at {where}")
            require(math.isclose(float(actual["bh"]), bh, rel_tol=1e-12, abs_tol=0),
                    f"BH mismatch at {where}")
            expected = {"rank": str(rank), "z_score": z, "significant": str(significant).lower(),
                        "activation": call, "overlap": str(overlap), "total": total,
                        "ratio_match": ratio_match, "counts_match": "true" if contrast == "ST11" else "NA",
                        "audit": "CONSISTENT" if contrast == "ST11" else "NO_COUNTS"}
            require(float(actual["ratio"]) == float(ratio), f"Exported ratio differs at {where}")
            for field, target in expected.items():
                require(actual[field] == target, f"{field} mismatch at {where}")
    return {"rows": len(records), "checked": len(records) if audit is not None else 0,
            "count_and_ratio_checks": verified, "missing_z": missing, "calls": calls,
            "significant": sum(hits.values()), "significant_calls": hits}



def check_comparison(directory, contrasts):
    groups = {}
    for records in contrasts.values():
        for _, name, score, _, z, *_ in records:
            selected = float(score) > THRESHOLD
            missing = z in ("#NUM!", "NaN")
            direction = 0
            if selected and not missing and abs(float(z)) >= 2:
                direction = 1 if float(z) > 0 else -1
            groups.setdefault(name, []).append((selected, direction, missing))
    with (directory / "comparison.tsv").open(encoding="utf-8", newline="") as stream:
        counts = Counter()
        for row in csv.DictReader(stream, delimiter="\t"):
            records = groups.pop(row["pathway"], None)
            require(records, "Unexpected or repeated pathway in comparison.tsv")
            selected = sum(item[0] for item in records)
            directions = {item[1] for item in records if item[1]}
            expected = {"reported": len(records), "unreported": len(contrasts) - len(records),
                        "significant": selected, "review": 0,
                        "significant_directional": sum(bool(item[1]) for item in records),
                        "missing_z": sum(item[2] for item in records)}
            require(all(row[k] == str(v) for k, v in expected.items()), "Contrast summary mismatch")
            require(row["both_directions"] == str(len(directions) == 2).lower(), "Direction mismatch")
            counts["distinct"] += 1
            counts["reported_in_both"] += int(len(records) == 2)
            counts["significant_in_both"] += int(selected == 2)
            counts["opposite_significant_directions"] += int(len(directions) == 2)
        require(not groups, "Missing pathways in comparison.tsv")
        return dict(counts)

def verify(directory, target, audit_dir=None):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(INPUT)
    sources, contrasts = {}, {}
    for number in BOOKS:
        key = f"ST{number}"
        contrasts[key], sources[key] = extract(directory, number)
        writer.writerows(contrasts[key])
    data = stream.getvalue().encode("utf-8")
    audit = None
    if audit_dir is not None:
        require(target.read_bytes() == data, "Existing TSV differs from pinned extraction")
        audit = read_audit(audit_dir)
    results = {name: summarize(rows, audit) for name, rows in contrasts.items()}
    require(not audit, "Unexpected additional Java output rows")
    if audit_dir is None:
        with target.open("xb") as output:
            output.write(data)
    return {"sources": sources, "tsv_sha256": sha(data), "contrasts": results,
            "comparison": check_comparison(audit_dir, contrasts) if audit_dir is not None else None,
            "thresholds": {"neglog10_bh_strictly_above": THRESHOLD, "bh_below": 0.05,
                           "abs_z_at_least": 2, "ratio_absolute_tolerance": RATIO_TOL},
            "total": sum(r["rows"] for r in results.values()),
            "checked": sum(r["checked"] for r in results.values())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("--audit", dest="audit_dir", type=Path)
    print(json.dumps(verify(**vars(parser.parse_args())), indent=2, sort_keys=True))
