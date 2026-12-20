#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the packaged P014 audit using Python 3.11+ and the original Table 15.

Independently read literal cell addresses, then test the workbook and an
equivalent gzip text export with three different sample orders. No licensed
searches or network access are required.
"""
import argparse
import gzip
import hashlib
import io
import json
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from decimal import Decimal
from pathlib import Path
from zipfile import ZipFile

ARTICLE = "https://doi.org/10.1038/s41586-025-09843-w"
SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851940.1/41586_2025_9843_MOESM17_ESM.xlsx"
PIN = "7cf929b216a3f8bcaef9639978e8dadd3db30100f150633d92d3586736d34603"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
ROWS = range(3, 36)
# Each triple names the peptide count, coverage and intensity columns on the sheet.
COLS = {"Fossil_Sm": "ENS", "Fossil_Gg": "FOT", "Fossil_Xi": "GPU", "Fossil_M-D": "HQV"}
PROJECTION = "ACBVTSU" + "GHFE" + "WROQNP"
HEADERS = {
    "groups": ("ROW PROTEIN_IDS GENE_NAMES PROTEIN_NAMES MEMBERS CON_IDS REV_IDS REVERSE "
               "CONTAMINANT SITE_ONLY MSMS REPORTED SUM DELTA STATUS").split(),
    "measurements": ("ROW SAMPLE PEPTIDES COVERAGE_PCT INTENSITY PEPTIDE_POSITIVE "
                     "COVERAGE_POSITIVE INTENSITY_POSITIVE").split(),
    "samples": ("SAMPLE GROUPS PEPTIDE_POSITIVE COVERAGE_POSITIVE INTENSITY_POSITIVE "
                "PEPTIDE_WITH_ZERO_INTENSITY INTENSITY_WITH_ZERO_PEPTIDES "
                "PEPTIDE_COVERAGE_MISMATCH MISSING_PEPTIDES MISSING_COVERAGE "
                "MISSING_INTENSITY INTENSITY_SUM").split(),
}
MATRICES = ("peptides", "coverage", "intensity")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cells(data):
    require(len(data) == 26640 and hashlib.sha256(data).hexdigest() == PIN,
            "Restore the unmodified P014 Supplementary Table 15 workbook")
    with ZipFile(io.BytesIO(data)) as book:
        def xml(part):
            return ET.fromstring(book.read(f"xl/{part}.xml"))

        names = [s.get("name") for s in xml("workbook").iter(NS+"sheet")]
        require(names == ["proteinGroups"], "Check workbook sheet order")
        shared = ["".join(t.text or "" for t in item.iter(NS+"t"))
                  for item in xml("sharedStrings").iter(NS+"si")]
        values = {}
        for cell in xml("worksheets/sheet1").iter(NS+"c"):
            ref = cell.get("r")
            if ref.rstrip("0123456789") not in set(PROJECTION):
                continue
            raw = cell.findtext(NS+"v")
            if raw is not None:
                require(ref not in values, f"Duplicate source cell {ref}")
                values[ref] = shared[int(raw)] if cell.get("t") == "s" else raw
    require({i for i in range(3, 42) if f"A{i}" in values} == set(ROWS),
            "Check the protein group row range")
    expected = {"A": "Protein IDs", "B": "Protein names", "C": "Gene names",
                "R": "Intensity", "W": "MS/MS count"}
    for name, (p, c, x) in COLS.items():
        expected[p] = f"Peptides {name}"
        expected[c] = f"Sequence coverage {name} [%]"
        expected[x] = f"Intensity {name}"
    require(sorted(expected) == sorted(PROJECTION), "Check the TSV projection")
    for col, title in expected.items():
        require(values[col+"2"] == title, f"Unexpected header at {col}2")
        for row in ROWS:
            ref = f"{col}{row}"
            require(values.get(ref) and not re.search(r"[\t\r\n]", values[ref]),
                    f"Check source cell {ref}")
    return values


def observations(v):
    data = {}
    for row in ROWS:
        for sample, (p, c, x) in COLS.items():
            count = int(v[f"{p}{row}"])
            coverage = Decimal(v[f"{c}{row}"])
            intensity = Decimal(v[f"{x}{row}"])
            require(count >= 0 and 0 <= coverage <= 100 and intensity >= 0,
                    f"Invalid source measurement at row {row}, {sample}")
            data[row, sample] = (count, coverage, intensity)
    return data


def expectations(v, data, order, offset):
    """Offset -1 accounts for the omitted worksheet title in the TSV projection."""
    result = {key: [] for key in (*HEADERS, *MATRICES)}
    for row in ROWS:
        ids = v[f"A{row}"].split(";")
        reported = Decimal(v[f"R{row}"])
        total = sum(data[row, name][2] for name in COLS)
        result["groups"].append([
            row + offset, v[f"A{row}"], v[f"C{row}"], v[f"B{row}"], len(ids),
            sum(s.startswith("CON__") for s in ids), sum(s.startswith("REV__") for s in ids),
            "NA", "NA", "NA", int(v[f"W{row}"]), reported, total, reported-total,
            "MATCH" if total == reported else "DIFFERENT"])
        for name in order:
            n, c, x = data[row, name]
            result["measurements"].append([row + offset, name, n, c, x,
                                           int(n > 0), int(c > 0), int(x > 0)])
        for k, table in enumerate(MATRICES):
            result[table].append([row + offset, v[f"A{row}"], *(data[row, name][k] for name in order)])
    for name in order:
        triples = [data[row, name] for row in ROWS]
        result["samples"].append([
            name, len(triples), sum(n > 0 for n, c, x in triples),
            sum(c > 0 for n, c, x in triples), sum(x > 0 for n, c, x in triples),
            sum(n > 0 and x == 0 for n, c, x in triples),
            sum(n == 0 and x > 0 for n, c, x in triples),
            sum((n > 0) != (c > 0) for n, c, x in triples),
            0, 0, 0, sum(x for n, c, x in triples)])
    return result


def study(v, data, expected):
    groups = [dict(zip(HEADERS["groups"], r, strict=True)) for r in expected["groups"]]
    samples = [dict(zip(HEADERS["samples"], r, strict=True)) for r in expected["samples"]]
    diffs = [dict(row=r["ROW"], reported=r["REPORTED"], specimen_sum=r["SUM"],
                  delta=r["DELTA"]) for r in groups if r["DELTA"] != 0]
    zeros = [f"{COLS[s][2]}{i}" for (i, s), (n, c, x) in data.items() if n > 0 and x == 0]
    require(len(diffs) == 14 and max(abs(d["delta"]) for d in diffs) == 4000000,
            "Check reported intensity discrepancies")
    require(zeros == ["S6", "V6", "S16", "U16", "S24", "T24", "U24"],
            "Check the zero-intensity cells")
    require(data[11, "Fossil_Sm"][2] == Decimal("1801799999.99999"),
            "Check S11 without rounding")
    collagen = {str(i): sorted(s for s in COLS if data[i, s][0] > 0) for i in ROWS
                if v[f"C{i}"].upper() == "COL1A2"}
    require(collagen == {"3": ["Fossil_M-D", "Fossil_Sm"], "4": ["Fossil_Sm"]},
            "Check the two collagen groups against the original worksheet")
    reported = sum(r["REPORTED"] for r in groups)
    total = sum(r["INTENSITY_SUM"] for r in samples)
    require(reported == 122657734900 and total == Decimal("122661708799.99999")
            and reported-total == sum(d["delta"] for d in diffs), "Check original totals")
    return dict(groups=len(groups), measurements=len(data), samples=samples,
                distinct_protein_ids=len({a for i in ROWS for a in v[f"A{i}"].split(";")}),
                multiple_ids=sum(r["MEMBERS"] > 1 for r in groups),
                msms=sum(r["MSMS"] for r in groups), reported_total=reported,
                specimen_sum=total, delta=reported-total, different_totals=len(diffs),
                discrepancies=diffs, peptide_with_zero_intensity=len(zeros),
                zero_intensity_cells=zeros, collagen_by_row=collagen,
                collagen_samples=sorted(set().union(*collagen.values())))


def check_table(file, header, expected):
    with file.open(encoding="utf8") as stream:
        lines = [line.removesuffix("\n").split("\t") for line in stream]
    require(len(lines) == len(expected)+1 and lines[0] == header,
            f"Check {file.name} header and row count")
    for line, (actual, wanted) in enumerate(zip(lines[1:], expected, strict=True), 2):
        require(len(actual) == len(header), f"Wrong field count in {file.name} line {line}")
        for key, text, ref in zip(header, actual, wanted, strict=True):
            if isinstance(ref, Decimal):
                ok = (re.fullmatch(r"-?[0-9]+(?:\.[0-9]+)?(?:[Ee][+-]?[0-9]+)?", text)
                      and Decimal(text) == ref)
            else:
                ok = text == str(ref)
            require(ok, f"{file.name} line {line}, {key} expected {ref!s}, received {text!r}")
    return len(header) * len(expected)


def compare(args, root, mode, source, order, expected):
    dest = root / mode
    command = [args.java, "-jar", args.jar, "protein-groups", "audit", "--format", mode,
               "--input", source, "--out", dest, "--no-config", "--no-log"]
    run = subprocess.run(command, cwd=root, capture_output=True, timeout=180)
    require(run.returncode == 0,
            f"Command failed for {mode}. {run.stderr.decode(errors='replace')[-600:]}")
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf8"))
    require(status["exit_code"] == 0 and status["status"] == "completed-with-warnings"
            and (dest / "WARNINGS.md").read_text(encoding="utf8").strip(),
            f"Check warning handling for {mode}")
    checked = {}
    digests = {}
    for name, records in expected.items():
        file = dest / f"{name}.tsv"
        header = HEADERS.get(name, ["ROW", "PROTEIN_IDS", *order])
        checked[file.name] = check_table(file, header, records)
        digests[file.name] = sha(file)
    return dict(sample_order=order, data_fields=sum(checked.values()), fields_by_file=checked,
                output_sha256=digests)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workbook", "java", "jar", "report"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Choose a new report path")
    args.report = args.report.resolve()
    for field in ("workbook", "java", "jar"):
        setattr(args, field, getattr(args, field).resolve(strict=True))
    require(args.workbook.stat().st_size == 26640, "Check the P014 Table 15 workbook size")
    jar = sha(args.jar)
    v = cells(args.workbook.read_bytes())
    data = observations(v)
    original = expectations(v, data, list(COLS), 0)
    summary = study(v, data, original)
    order = sorted(COLS, key=lambda name: PROJECTION.index(COLS[name][0]))
    exported = expectations(v, data, order, -1)
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp).resolve()
        file = root / "proteinGroups.tsv.gz"
        text = "".join("\t".join(v[f"{c}{i}"] for c in PROJECTION)+"\n" for i in [2, *ROWS])
        file.write_bytes(gzip.compress(text.encode("utf8"), mtime=0))
        direct = compare(args, root, "p014", args.workbook, list(COLS), original)
        tsv = compare(args, root, "tsv", file, order, exported)
        require(gzip.decompress(file.read_bytes()) == text.encode("utf8"),
                "TSV input changed during comparison")
    require(sha(args.jar) == jar and sha(args.workbook) == PIN,
            "The JAR or study workbook changed during comparison")
    warnings = [
        "Keep reported totals and specimen sums separate. Check the 14 differences.",
        "Seven positive peptide counts have zero intensity. Preserve the reported zeros.",
        "MaxQuant and MaxDIA execution skipped. Table 15 does not identify the acquisition mode.",
    ]
    result = dict(status="PASS", article=ARTICLE, workbook=SOURCE, workbook_sha256=PIN,
                  worksheet="proteinGroups", jar_sha256=jar, p014=direct, tsv=tsv,
                  tsv_columns=PROJECTION, tsv_text_sha256=hashlib.sha256(text.encode("utf8")).hexdigest(),
                  warnings=warnings, **summary)
    with args.report.open("x", encoding="utf8", newline="\n") as output:
        json.dump(result, output, default=str, indent=2, sort_keys=True)
        output.write("\n")
    print(f"PASS. Verified {direct['data_fields']} fields per format in six outputs.")
    for item in warnings:
        print("WARNING. "+item, file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
        sys.exit(f"Verification failed. {error}")
