# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare cached GSE299740 well assignments with the deposited cell metadata.

This check is specific to the pinned Parse workbook. It uses only saved values,
never runs macros or formulas, and does not infer a loading fraction from counts.
"""

from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BOOK = "GSE299740_Parse_Biosciences_Evercode_WT_Sample_Loading_Table_v2.xlsx"
META = "GSE299740_cell_metadata.csv.gz"
PINS = {
    BOOK: "b98e593b23a5192c22f5656ded4c06fbf36b74011dbcc0160fdb3551586d2200",
    META: "d5748ee177ee5d592e7950212d40b7e563d85dd2c1a9e4d5ba2374fbd4cd7f8c",
}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def _pinned(ref, name):
    data = (ref / name).read_bytes()
    if sha256(data).hexdigest() != PINS[name]:
        raise ValueError(f"Unexpected GSE299740 source digest for {name}")
    return BytesIO(data)


def _workbook(ref):
    with ZipFile(_pinned(ref, BOOK)) as z:
        text = ET.fromstring(z.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in item.iter(NS + "t")) for item in text]

        def cached(number):
            sheet = ET.fromstring(z.read(f"xl/worksheets/sheet{number}.xml"))
            values = {}
            for cell in sheet.iter(NS + "c"):
                value = cell.findtext(NS + "v")
                if value:
                    values[cell.attrib["r"]] = strings[int(value)] if cell.get("t") == "s" else value
            return values

        loading, plate = cached(1), cached(2)
    names, assigned = {}, {}
    for i in range(1, 1 + int(loading["C23"])):
        src = 26 + i
        name = loading[f"B{src}"]
        if (int(loading[f"A{src}"]) != i or int(plate[f"C{23+i}"]) != i
                or name != plate[f"E{23+i}"]):
            raise ValueError(f"Inconsistent cached workbook sample {i}")
        names[i] = name
        assigned[i] = int(loading[f"E{src}"])

    lookup = {int(plate[f"P{r}"]): int(plate[f"Q{r}"]) for r in range(10, 60) if f"P{r}" in plate}
    wells = {}
    for j in range(48):
        row, col = divmod(j, 12)
        label = plate[f"B{10+row}"] + plate[f"{chr(67+col)}9"]
        sample = int(plate[f"{chr(67+col)}{10+row}"])
        if (lookup.get(j + 1) != sample
                or label != f"{chr(65+row)}{col+1}" or sample not in names):
            raise ValueError(f"Inconsistent cached plate assignment for well {j+1}")
        wells[j+1] = label, sample
    if Counter(sample for _, sample in wells.values()) != assigned:
        raise ValueError("Assigned well totals differ across workbook sheets")
    return names, wells, {
        "target_barcoded_cells": int(loading["C24"]),
        "cached_fraction_sum": loading["C77"],
        "cached_fraction_warning": loading["C78"],
        "cached_warning_samples": [i for i in names if loading.get(f"K{26+i}", "").startswith("CRITICAL")],
    }


def verify(ref: Path) -> dict:
    """Check all P158 wells and barcode coordinates, returning aggregate counts only."""
    names, wells, plan = _workbook(ref)
    # The submitted data preserve even the final space in sample 11 as an underscore.
    labels = {i: name.replace(" ", "_") for i, name in names.items()}
    if len(set(labels.values())) != len(labels):
        raise ValueError("Workbook sample labels collide after replacing spaces")

    observed = defaultdict(Counter)
    coverage = set()
    seen, bare = set(), Counter()
    raw_differences = 0
    sublibraries = [f"s{i}" for i in range(1, 9)]
    with gzip.open(_pinned(ref, META), "rt", encoding="utf-8", newline="") as handle:
        for n, row in enumerate(csv.DictReader(handle), 1):
            key = row["bc_wells"]
            barcode, _, sub = key.partition("__")
            if key in seen or sub not in sublibraries:
                raise ValueError(f"Duplicate or invalid sublibrary barcode at row {n}")
            seen.add(key)
            bare[barcode] += 1
            indexes = [int(row[f"bc{i}_wind"]) for i in (1, 2, 3)]
            if barcode != "_".join(f"{i:02d}" for i in indexes):
                raise ValueError(f"Well indexes disagree with barcode at row {n}")
            for k, index in enumerate(indexes, 1):
                r, c = divmod(index - 1, 12)
                if not 0 <= r < 8 or row[f"bc{k}_well"] != f"{chr(65+r)}{c+1}":
                    raise ValueError(f"Well coordinate mismatch in round {k} at row {n}")
            entry = wells.get(indexes[0])
            if entry is None or entry[0] != row["bc1_well"] or labels[entry[1]] != row["sample"]:
                raise ValueError(f"Sample differs from the cached first-round plate at row {n}")
            sample = entry[1]
            raw_differences += names[sample] != row["sample"]
            coverage.add((indexes[0], sub))
            observed[sample][sub] += 1
    if len(seen) != 82954 or len(coverage) != len(sublibraries) * len(wells):
        raise ValueError("Incomplete GSE299740 plate or sublibrary coverage")
    return {
        "status": "PASS",
        "scope": "Cached first-round well assignments versus deposited cell metadata only",
        "workbook": plan,
        "sample_name_rule": "Replace each ASCII space by an underscore without trimming",
        "literal_name_differences": raw_differences,
        "sample_mismatches_after_comparison_rule": 0,
        "cells": len(seen),
        "distinct_unqualified_barcodes": len(bare),
        "barcodes_reused_across_sublibraries": sum(count > 1 for count in bare.values()),
        "wells": len(wells),
        "well_sublibrary_pairs": len(coverage),
        "sublibrary_cells": {sub: sum(v[sub] for v in observed.values()) for sub in sublibraries},
        "samples": [
            {"number": i, "workbook_name": name, "metadata_name": labels[i],
             "cells": sum(observed[i].values()), "cells_by_sublibrary": dict(observed[i])}
            for i, name in names.items()
        ],
    }
