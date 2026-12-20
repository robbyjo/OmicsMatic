# SPDX-License-Identifier: GPL-3.0-or-later
"""Reconcile published R006 CNA counts and chromosome annotations, without patient-level output."""
import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import re
from statistics import median
import sys
import xml.etree.ElementTree as ET
import zipfile

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx"
SHA256 = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"
SIZE = 48703
EVENT = re.compile(r"chr ([1-9]|1[0-9]|2[0-2]|X|Y): (CN-LOH|loss, -1 copy|gain, \+1 copy)")
CLASSES = {"CN-LOH": "CN-LOH", "loss, -1 copy": "loss", "gain, +1 copy": "gain"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_table(book, strings, number, header, size):
    sheet = ET.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
    records = {}
    for row in sheet.findall(".//{*}sheetData/{*}row"):
        i = int(row.get("r"))
        if not 2 <= i <= size + 2:
            continue
        fields = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is None:
                continue
            key = cell.get("r").rstrip("0123456789")
            require(key not in fields, f"Table {number} has duplicate cells")
            fields[key] = strings[int(value)] if cell.get("t") == "s" else value
        require(set(fields) == {"A", "B", "C"}, f"Table {number} columns differ")
        sample, label, count = (fields[k] for k in "ABC")
        if i == 2:
            require((sample, label, count) == header, f"Table {number} header differs")
            continue
        require(sample and sample not in records, f"Table {number} sample key missing or duplicated")
        require(count.isdecimal(), f"Table {number} requires a nonnegative integer count")
        records[sample] = (label, int(count))
    require(len(records) == size, f"Table {number} coverage differs")
    return records


def describe(values):
    counts = list(values)
    return dict(samples=len(counts), events=sum(counts), positive=sum(x > 0 for x in counts),
                zero=counts.count(0), minimum=min(counts), median=median(counts), maximum=max(counts))


def events(text):
    if text == "cytogenetically normal":
        return []
    calls = []
    # The comma before a signed copy change is part of the event.
    for entry in re.split(r", (?=chr )", text):
        match = EVENT.fullmatch(entry)
        require(match, "Unrecognized Table 6 chromosome or CNA description")
        calls.append((match[1], CLASSES[match[2]]))
    return calls


def audit(data):
    require(len(data) == SIZE and hashlib.sha256(data).hexdigest() == SHA256,
            f"Workbook differs from the pinned supplement. Obtain the unmodified file from {SOURCE}")
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        names = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        require([n.get("name") for n in names[4:6]] == ["supp table 5", "supp table 6"],
                "Expected Supplementary Tables 5 and 6")
        strings = ["".join(t.text or "" for t in x.findall(".//{*}t"))
                   for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        totals = read_table(book, strings, 5, ("Sample ID", "2022 ELN genetic-risk group",
                                              "Number of CNAs"), 100)
        details = read_table(book, strings, 6, ("Sample ID", "NGS CNA", "CNA number by NGS"), 37)
    require(details.keys() <= totals.keys(), "Table 6 has samples absent from Table 5")
    groups = {g: describe(n for label, n in totals.values() if label == g)
              for g in sorted({label for label, n in totals.values()})}
    by_class, by_sample, by_chromosome, overlap_groups = Counter(), Counter(), {}, Counter()
    for sample, (text, count) in details.items():
        group, total = totals[sample]
        calls = events(text)
        require(len(calls) == count == total, "Event count disagrees with Table 5 or Table 6")
        overlap_groups[group] += 1
        by_sample.update({kind for _, kind in calls})
        for chrom, kind in calls:
            by_class[kind] += 1
            by_chromosome.setdefault(chrom, Counter())[kind] += 1
    table5 = describe(n for _, n in totals.values())
    table6 = describe(n for _, n in details.values())
    require((table5["events"], table5["positive"]) == (145, 48), "Table 5 totals differ")
    require((table6["events"], table6["positive"]) == (15, 8), "Table 6 totals differ")
    require(by_class == {"loss": 7, "gain": 1, "CN-LOH": 7}, "Table 6 event classes differ")
    require(overlap_groups == {"Intermediate": 37}, "Unexpected group in the Table 6 subset")
    table5["groups"] = groups
    table6.update(events_by_class=by_class, samples_by_class=by_sample,
                  chromosome_events=by_chromosome, groups=overlap_groups)
    return dict(status="PASS", source_url=SOURCE, workbook_sha256=SHA256,
                table5=table5, table6=table6,
                reconciliation=dict(matched_samples=len(details), matching_counts=len(details),
                                    samples_without_detail=len(totals)-len(details),
                                    events_without_detail=table5["events"]-table6["events"]),
                scope="Published counts only. Table 6 overlaps Table 5. Missing chromosome detail "
                      "does not mean zero events. No copy-number calling or clinical interpretation.")


class Arguments(argparse.ArgumentParser):
    def error(self, message):
        super().error("FAIL2. " + message + ". Supply --workbook FILE --out NEW.json")


def main():
    parser = Arguments(description=__doc__, allow_abbrev=False)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        with args.workbook.open("rb") as handle:
            data = handle.read(SIZE + 1)
    except FileNotFoundError:
        print(f"SKIP3. Restore the original R006 workbook from {SOURCE} and rerun.", file=sys.stderr)
        return 3
    except OSError as error:
        print(f"FAIL2. Check the workbook path and read access. {error}", file=sys.stderr)
        return 2
    try:
        report = audit(data)
    except (ValueError, KeyError, IndexError, TypeError, ET.ParseError, zipfile.BadZipFile) as error:
        print(f"FAIL2. {error}. Check the original XLSX without resaving it.", file=sys.stderr)
        return 2
    try:
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            json.dump(report, output, sort_keys=True, indent=2)
            output.write("\n")
    except OSError as error:
        print(f"FAIL2. Choose a new file in an existing writable directory. {error}", file=sys.stderr)
        return 2
    print("PASS. Reconciled all 37 detailed samples with the 100 published totals.")
    print("WARNING. Chromosome detail is absent for 63 samples. Do not infer zero events.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
