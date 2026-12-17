# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract P073 published event counts and a separate set of reported coordinate links."""
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_BOOKS = {
    4: ("41588_2024_2019_MOESM4_ESM.xlsx", 395416,
        "8461899b50e85766188f0d98cb983558b0f0715d20b253900caf516684361b6e"),
    7: ("41588_2024_2019_MOESM7_ESM.xlsx", 112496,
        "c0f1969403882e0567486b6a4fe8524134d194d39e4ae5dad321a7a57272d380"),
}


def _read(source, number, sheet):
    name, size, digest = _BOOKS[number]
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/PMC11631754.1/{name}"
    data = (source / name).read_bytes()
    if len(data) != size or sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected P073 workbook. Restore {url} and check SHA-256 {digest}")
    meta = dict(paper="P073", doi="10.1038/s41588-024-02019-8", file=name,
                url=url, bytes=size, sha256=digest,
                figure_script="https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/"
                              "81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure5/Figure5D.R",
                figure_script_sha256="e596a3334cd96763c5b41e492733902e5e72926500b3d359bdaf512daba368f9")
    table = {}
    with ZipFile(BytesIO(data)) as book:
        strings = ["".join(node.itertext()) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        tree = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
        for row in tree.iter(_NS + "row"):
            cells = {}
            for cell in row.findall(_NS + "c"):
                col = cell.get("r").rstrip("0123456789")
                value = cell.findtext(_NS + "v", "")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                if value:
                    cells[col] = value
            if cells:
                table[int(row.get("r"))] = cells
    return meta, table


def _write(output, header, rows):
    with output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def prepare(source: Path, output: Path):
    """One unit of flow per cell-type-specific event in Supplementary Table 10."""
    meta, table = _read(source, 4, 11)
    if table[3] != {"A": "cis-eGene", "B": "trans-sGene", "C": "Cell type", "D": "H4"}:
        raise ValueError("Unexpected P073 Supplementary Table 10 headings")
    rows, events = [], set()
    for number, record in table.items():
        if number < 4:
            continue
        left, right, cell = record["A"], record["B"], record["C"]
        if not 0.75 < float(record["D"]) <= 1:
            raise ValueError(f"Unexpected published H4 at Table 10 row {number}")
        events.add((left, right, cell))
        rows.append((f"ST10_{number}", left, right, 1))

    pairs = {(left, right) for _, left, right, _ in rows}
    labels = {label for pair in pairs for label in pair}
    if (len(rows), len(events), len(pairs), len(labels)) != (18, 18, 13, 24):
        raise ValueError("Unexpected event counts in P073 Supplementary Table 10")
    _write(output, "id source target weight", rows)
    return dict(meta, rows=len(rows), total_weight=sum(row[3] for row in rows),
                distinct_pairs=len(pairs), sectors=len(labels), article_events=17,
                evidence=[
                    "P073 Supplementary Table 10, worksheet 11 rows 4-21. Columns A and B are "
                    "the published endpoints. Each row counts once, including six cell types for one pair.",
                    "The article links Figure 5d with Table 10. The authors used circlize::circos.genomicLink.",
                ],
                caveats=[
                    "WARNING — The article reports 17 events. Table 10 contains 18 distinct events "
                    "above the stated H4 threshold. All 18 are retained.",
                    "This categorical view uses unit event counts. The original genomic layout, "
                    "cell-type colors and authors' local coordinate joins are outside this comparison.",
                ])


def _interval(identifier):
    # Figure5D.R takes the reported position and adds one for the link endpoint.
    chrom, position, _ = identifier.split(":", 2)
    start = int(position)
    if not chrom or start < 1:
        raise ValueError(f"Invalid coordinate in {identifier}")
    return chrom, start, start + 1


def prepare_p073(source: Path, output: Path):
    """Use the coordinates in Figure 5a Source Data 2 as a separate genomic link example."""
    meta, table = _read(source, 7, 1)
    if table[3]["C"] != "Intron ID" or table[3]["D"] != "Variant ID":
        raise ValueError("Unexpected P073 Source Data 2 headings")
    rows = []
    for number, record in table.items():
        if number < 4:
            continue
        rows.append((f"SD2_{number}", *_interval(record["D"]), *_interval(record["C"])))
    labels = {row[i] for row in rows for i in (1, 4)}
    unique = {row[1:] for row in rows}
    same = sum(row[1] == row[4] for row in rows)
    if (len(rows), len(unique), len(labels), same) != (992, 986, 22, 58):
        raise ValueError("Unexpected coordinate counts in P073 Source Data 2")
    _write(output, "id source start1 end1 target start2 end2", rows)
    return dict(meta, rows=len(rows), distinct_coordinate_pairs=len(unique), sectors=len(labels),
                same_chromosome=same, different_chromosome=len(rows) - same,
                evidence=[
                    "Source Data 2, Figure 5a, worksheet 1 rows 4-995. Source chromosome and position "
                    "come from column D, target chromosome and intron start from column C.",
                    "Keep original starts without coordinate conversion and use end = start + 1 "
                    "as in Figure5D.R. All published rows are retained, including repeated endpoints.",
                ],
                caveats=[
                    "The workbook describes panel 5a. Its links illustrate the coordinate convention "
                    "separately from panel 5d, which depends on local overlap and filtering tables.",
                    "No gene positions, chromosome lengths or unreported links are inferred.",
                ])
