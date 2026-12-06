#!/usr/bin/env python3
"""Derive the declared 301-bp summit windows from the authors' primary BEDs or the secondary GEO peak workbook."""
import argparse
import json
from pathlib import Path
from xml.etree import ElementTree as ET
import zipfile


def emit(out, chromosome, zero_based_summit, fields, sizes):
    size = sizes[chromosome]
    if not 0 <= zero_based_summit < size:
        raise ValueError("Summit is outside the declared reference chromosome")
    start, end = max(0, zero_based_summit - 150), min(size, zero_based_summit + 151)
    out.write("\t".join([chromosome, str(start), str(end), *fields]) + "\n")
    return int(end - start != 301)


def primary(folder, out, sizes):
    results = {}
    for factor in ("OCT4", "SOX2", "KLF4", "cMYC"):
        file = folder / ("OSKM48hr" + factor + "_summits.bed")
        rows = clipped = 0
        with file.open() as source, (out / (factor + ".bed")).open("x") as target:
            for line in source:
                values = line.rstrip("\r\n").split("\t")
                start, end = int(values[1]), int(values[2])
                if end != start + 1:
                    raise ValueError("The author BED contains a non-summit interval")
                clipped += emit(target, values[0], start, values[3:], sizes)
                rows += 1
        results[factor] = {"rows": rows, "reference_boundary_clipped": clipped}
    return results


def secondary(file, out, sizes):
    x = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    source_names = {"d3_oct_peaks":"Day3", "ips_oct_peaks":"iPSC"}
    results = {}
    with zipfile.ZipFile(file) as book:
        workbook = ET.fromstring(book.read("xl/workbook.xml"))
        targets = {r.get("Id"):r.get("Target") for r in ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))}
        shared = ["".join(n.itertext()) for n in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        for sheet in workbook.iter(x + "sheet"):
            name = sheet.get("name")
            if name not in source_names:
                continue
            key = source_names[name]
            target = targets[sheet.attrib[rel]]
            member = target.lstrip("/") if target.startswith("/") else "xl/" + target
            rows, clipped, header = 0, 0, None
            with book.open(member) as xml, (out / (key + ".bed")).open("x") as bed:
                for _, row in ET.iterparse(xml, events=["end"]):
                    if row.tag != x + "row":
                        continue
                    cells = []
                    for cell in row:
                        value = cell.findtext(x+"v", default="")
                        cells.append(shared[int(value)] if cell.get("t") == "s" else value)
                    if cells and cells[0] == "chr":
                        header = cells
                        if header[:5] != ["chr", "start", "end", "length", "abs_summit"] or header[-1] != "name":
                            raise ValueError("Unknown MACS XLS header in " + name)
                    elif header is not None and cells and cells[0]:
                        if len(cells) != len(header):
                            raise ValueError("Ragged peak call in " + name)
                        start, end, length, summit = map(int, cells[1:5])
                        if not (start <= summit <= end and end - start + 1 == length):
                            raise ValueError("Inconsistent MACS one-based closed peak geometry")
                        clipped += emit(bed, cells[0], summit - 1, [cells[-1]], sizes)
                        rows += 1
                    row.clear()
            if not rows:
                raise ValueError("Missing MACS peaks in " + name)
            results[name] = {"rows": rows, "reference_boundary_clipped": clipped}
    if set(results) != set(source_names):
        raise ValueError("Missing expected original worksheet")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["primary", "secondary"])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--chrom-sizes", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    with args.chrom_sizes.open() as lengths:
        sizes = {name:int(size) for name,size in (line.split() for line in lengths)}
    result = primary(args.input, args.out, sizes) if args.mode == "primary" else secondary(args.input, args.out, sizes)
    print(json.dumps(result, sort_keys=True))
