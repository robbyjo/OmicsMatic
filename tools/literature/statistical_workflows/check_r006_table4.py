"""Check OmicsMatic EnFusion criterion outputs against the caller lists in R006 Supplementary Table 4."""
import argparse
import collections
import csv
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

WORKBOOK_SHA = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
HEADERS = ["Ordered Fusion", "Chr1", "Break1", "Chr2", "Break2", "Tools"]
COLUMNS = ["sample", "gene1", "chr1", "pos1", "strand1", "gene2", "chr2", "pos2", "strand2",
           "caller", "supporting_reads", "background_frequency"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_sheet(path):
    require(digest(path) == WORKBOOK_SHA, "Supply the original R006 supplementary workbook.")
    with zipfile.ZipFile(path) as archive:
        strings = ["".join(i.itertext()) for i in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet4.xml"))
    cells = {}
    for node in sheet.findall(".//m:sheetData/m:row/m:c", NS):
        value = node.findtext("m:v", None, NS)
        if value is not None:
            cells[node.get("r")] = strings[int(value)] if node.get("t") == "s" else value
    require([cells[f"{c}2"] for c in "ABCDEF"] == HEADERS and "Gene fusions" in cells["A1"],
            "Cannot identify the original Table 4 headings.")
    for node in sheet.findall(".//m:mergeCell", NS):
        match = re.fullmatch(r"([A-E])(\d+):\1(\d+)", node.get("ref"))
        if match:
            col, start, end = match.groups()
            for row in range(int(start) + 1, int(end) + 1):
                require(f"{col}{row}" not in cells, "Unexpected populated cell in a merged range.")
                cells[f"{col}{row}"] = cells[f"{col}{start}"]
    evidence_rows = sorted(int(key[1:]) for key in cells if re.fullmatch(r"F\d+", key) and int(key[1:]) > 2)
    return [(i, [cells[f"{col}{i}"] for col in "ABCDEF"]) for i in evidence_rows]


def write_input(source, out):
    thresholds = collections.Counter()
    callers = collections.Counter()
    distances = collections.Counter()
    events = set()
    pairs = set()
    expected = {}
    with (out / "calls.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        for row, (pair, chr1, pos1, chr2, pos2, names) in read_sheet(source):
            gene1, gene2 = re.split(r"::|>>", pair)
            tools = [name for name in names.split(",") if name]
            require(len(tools) == len(set(tools)), f"Repeated caller on workbook row {row}.")
            sample = f"Table4-row-{row}"
            distance = "pass" if chr1 != chr2 or abs(int(pos1) - int(pos2)) > 200000 else "unknown"
            enough = len(tools) >= 3
            thresholds[len(tools)] += 1
            distances[distance] += 1
            callers.update(tools)
            events.add((gene1, gene2, chr1, pos1, chr2, pos2))
            pairs.add((gene1, gene2))
            expected[sample] = {
                "caller_count": str(len(tools)), "caller_spellings": ",".join(sorted(tools)),
                "caller_rule": "pass" if enough else "fail", "distance_rule": distance,
                "reads_rule": "unknown", "frequency_rule": "unknown",
                "decision": "incomplete" if enough else "criteria_failed",
            }
            for caller in tools:
                writer.writerow([sample, gene1, chr1, pos1, "NA", gene2, chr2, pos2, "NA", caller, "NA", "NA"])
    require(thresholds == {1: 11, 2: 19, 3: 3, 4: 9, 5: 38}, "Unexpected published caller distribution.")
    total = sum(thresholds.values())
    passed = sum(count for number, count in thresholds.items() if number >= 3)
    report = dict(workbook_sha256=WORKBOOK_SHA, table_rows=total, distinct_position_pairs=len(events),
                  distinct_gene_pairs=len(pairs), caller_observations=sum(callers.values()),
                  caller_count_distribution=dict(thresholds), caller_frequency=dict(callers),
                  distance_rule_counts=dict(distances), minimum_three_pass=passed, minimum_three_fail=total-passed,
                  per_caller_read_support_available=False, internal_cohort_recurrence_available=False,
                  strands_available=False, known_pair_list_available=False)
    return expected, report


def compare(jar, out, expected):
    command = ["java", "-jar", str(jar.resolve()), "study-stats", "enfusion", "--input", str(out / "calls.tsv"),
               "--out", str(out / "package"), "--no-log", "--no-config"]
    subprocess.run(command, check=True)
    with (out / "package/events.tsv").open(encoding="utf-8", newline="") as stream:
        observed = list(csv.DictReader(stream, delimiter="\t"))
    require(len(observed) == len(expected) and {r["sample"] for r in observed} == expected.keys(),
            "The output does not contain each published event row exactly once.")
    for row in observed:
        for field, value in expected[row["sample"]].items():
            require(row[field] == value, f'Workbook {row["sample"]}, {field}: expected {value}, received {row[field]}.')
    warning = (out / "package/WARNINGS.md").read_text(encoding="utf-8")
    require("incomplete criterion evidence" in warning, "Missing warning about unavailable caller evidence.")
    return dict(rows_checked=len(observed), number_of_fields_per_row=len(next(iter(expected.values()))),
                jar_sha256=digest(jar))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True, help="Original 41588_2024_1929_MOESM4_ESM.xlsx")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--jar", type=Path, help="Compare the native filter against the workbook")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    expected, report = write_input(args.workbook, out)
    if args.jar:
        report.update(compare(args.jar, out, expected))
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
