#!/usr/bin/env python3
"""Compare original Harmony cell exports with the two published CPPAnalyzer filtering runs."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics

METRIC = "Cells - Morphology_Nucleus Area [µm²]"
PLATE = "MW00923052901"
OBJECTS = "objects_population - cells.first-three-wells.txt"
MODES = {
    "complete": ("MW009_U2OS_UnNormalized_2025_12_19 11_37_03.csv", 0, math.inf),
    "area120to1000": ("MW009_U2OS_UnNormalized_2025_12_16 15_23_37.csv", 120, 1000),
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def summarize(values):
    return {"n": len(values), "mean": statistics.fmean(values), "median": statistics.median(values),
            "min": min(values), "max": max(values), "sum": math.fsum(values)}


def read_export(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        for row in rows:
            if row and row[0] == "[Data]":
                break
        header = next(rows)
        yield header
        for row in rows:
            if len(row) != len(header):
                raise ValueError("Unexpected export row width")
            yield row


def compare(refs):
    all_rows = read_export(refs / OBJECTS)
    header = next(all_rows)
    indices = [i for i, name in enumerate(header)
               if name.startswith("Cells ") and "Object No" not in name and "ROI" not in name]
    assert len(header) == 880 and len(indices) == 861
    complete_list = (refs / "complete-columns.txt").read_text(encoding="utf-8").splitlines()
    assert [header[i] for i in indices] == complete_list
    metric_index = header.index(METRIC)
    with (refs / "excluded-wells.tsv").open() as stream:
        excluded = {r["well"] for r in csv.DictReader(stream, delimiter="\t") if r["plate"] == PLATE}
    values = {k: collections.defaultdict(list) for k in ("raw", *MODES)}
    fields = collections.Counter()
    na_tokens = collections.Counter()
    objects = set()
    boundary = 0
    for row in all_rows:
        y, x, plane, time, field, obj = map(int, row[:6])
        key = (y, x, plane, time, field, obj)
        assert key not in objects and (plane, time) == (1, 0)
        objects.add(key)
        well = f"{chr(64+y)}{x:02}"
        fields[(well, field)] += 1
        val = float(row[metric_index])
        values["raw"][well].append(val)
        boundary += val in (120, 1000)
        missing = [row[i] for i in indices if not row[i] or row[i] in ("NaN", "NA")]
        na_tokens.update(missing)
        if missing or well in excluded:
            continue
        for name, (_, low, high) in MODES.items():
            if low <= val <= high:
                values[name][well].append(val)
    modes = {mode: {k: summarize(v) for k, v in sorted(groups.items())} for mode, groups in values.items()}
    for mode, (filename, _, _) in MODES.items():
        with (refs / filename).open(encoding="utf-8-sig", newline="") as stream:
            observed = {r["Well Position"]: (int(r["NumberCells"]), float(r[f"Median({METRIC})"]))
                        for r in csv.DictReader(stream) if r["ScreenPlateID"] == PLATE}
        assert "A01" not in observed
        for well, measurements in modes[mode].items():
            n, median = observed[well]
            assert (measurements["n"], measurements["median"]) == (n, median)
            measurements["released_NumberCells"] = n
            measurements["released_median"] = median

    plate = read_export(refs / "PlateResults.txt")
    titles = next(plate)
    count_field = "Nuclei in confirmed total cell region - Number of Objects"
    area_field = "Nuclei in confirmed total cell region - Nucleus Area [µm²] - Mean per Well"
    counts, areas, coordinates = [], [], set()
    for row in plate:
        key = tuple(int(x) for x in row[:3])
        assert key not in coordinates
        coordinates.add(key)
        counts.append(int(row[titles.index(count_field)]))
        areas.append(float(row[titles.index(area_field)]))
    assert len(titles) == 288 and len(counts) == 308 and sum(counts) == 671679

    return {
        "metric": METRIC, "plate": PLATE, "biological_replicate": 1, "plane": 1, "timepoint": 0,
        "original_cell_slice": OBJECTS, "slice_sha256": sha(refs / OBJECTS),
        "slice_definition": "Exact source preamble, headers and consecutive rows from A01 through A03, ending before the first A04 row. All five fields in each well.",
        "groups": modes,
        "field_counts": {well: {str(f): n for (w, f), n in sorted(fields.items()) if w == well}
                         for well in sorted(values["raw"])},
        "excluded_wells_for_this_plate": sorted(excluded), "working_features_after_name_filter": len(indices),
        "actual_missing_tokens_in_selected_feature_values": dict(na_tokens),
        "nuclear_area_exactly_120_or_1000_in_slice": boundary,
        "original_plate_filtering": {"observed_original_features": 861, "features_retained_after_missing_filter": 861,
            "full_plate_rows_before_filters": 766504, "full_plate_rows_after_complete": 741398,
            "full_plate_rows_after_complete_and_area": 669436,
            "source": "Original Fig2_QC_sourcedata.zip FilteringReports/CellReportFiltering-mw00923052901_.csv for each analysis"},
        "source_tables": {mode: {"file": x[0], "sha256": sha(refs / x[0])} for mode,x in MODES.items()},
        "plate_fixture": {"file": "PlateResults.txt", "sha256": sha(refs / "PlateResults.txt"),
            "reference": "Independent compound-screening repository plate 1; separate experiment",
            "rows": len(counts), "columns": len(titles), "distinct_well_timepoints": len(coordinates),
            "timepoints": sorted({k[2] for k in coordinates}), "count_column": count_field,
            "count_sum": sum(counts), "count_range": [min(counts),max(counts)], "area_column": area_field,
            "per_well_area_values": summarize(areas),
            "positive_wells_at_least_1000_nuclei": sum(n >= 1000 for n in counts)},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    with args.out.open("x", encoding="utf-8", newline="\n") as target:
        json.dump(compare(args.refs), target, ensure_ascii=False, indent=2)
        target.write("\n")
