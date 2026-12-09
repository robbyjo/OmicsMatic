"""Summarize the published mitochondrial QC columns. Write only cohort aggregates."""
import argparse
import json
import re
from pathlib import Path
from statistics import median

from openpyxl import load_workbook


def describe(values):
    return {
        "count": len(values),
        "minimum_percent": round(min(values), 6) if values else None,
        "median_percent": round(median(values), 6) if values else None,
        "maximum_percent": round(max(values), 6) if values else None,
        "over_5_percent": sum(round(value, 8) > 5 for value in values),
    }


def southern(path):
    rows = list(load_workbook(path, read_only=True, data_only=True)["Supplementary Data File 1"].values)
    assert rows[0][1] == "Lab ID" and "Auth. Point" in rows[1][23] and "Green" in rows[1][22]
    pattern = re.compile(r"\s*(\d+(?:\.\d+)?)\s*\(\s*(\d+(?:\.\d+)?)\s*-\s*(\d+(?:\.\d+)?)\s*\)\s*(†)?\s*")
    estimates = {}
    for row in rows[2:]:
        if row[23] is None:
            continue
        match = pattern.fullmatch(str(row[23]))
        if not match or not isinstance(row[1], str):
            raise ValueError("Unrecognized mitochondrial authenticity entry")
        point, lower, upper = map(float, match.group(1, 2, 3))
        if not (0 <= point <= 1 and 0 <= lower <= upper <= 1):
            raise ValueError("Authenticity or quantiles outside their domain")
        key = row[1].strip().lower()
        if key in estimates:
            raise ValueError("Duplicate laboratory identifier")
        estimates[key] = (
            100 * (1 - point), 100 * (1 - upper), 100 * (1 - lower), bool(match.group(4))
        )
    groups = {
        "all": list(estimates.values()),
        "blunt_end_dagger": [v for v in estimates.values() if v[3]],
        "without_dagger": [v for v in estimates.values() if not v[3]],
    }
    summary = {
        name: {
            "point": describe([v[0] for v in group]),
            "interval_lower": describe([v[1] for v in group]),
            "interval_upper": describe([v[2] for v in group]),
        } for name, group in groups.items()
    }
    return summary, estimates


def shimao(path):
    rows = list(load_workbook(path, read_only=True, data_only=True)["S1.Sample info."].values)
    assert rows[1][14:16] == ("Contam_mt DNA%_Orig", "Contam_mtDNA%_filter")
    pattern = re.compile(r"\s*(\d+(?:\.\d+)?)\s*(\(c\))?\s*")
    data = []
    for row in rows[2:]:
        if row[1] not in {"M", "F", "U"}:
            continue
        record = []
        for value in row[14:16]:
            if value is None or str(value).strip() == "–":
                record.append(None)
                continue
            match = pattern.fullmatch(str(value))
            if not match or not 0 <= float(match.group(1)) <= 100:
                raise ValueError("Unrecognized mitochondrial contamination entry")
            record.append((float(match.group(1)), bool(match.group(2))))
        data.append(record)
    summary = {"study_rows": len(data)}
    for index, field in enumerate(["original", "filtered"]):
        reported = [r[index] for r in data if r[index] is not None]
        summary[field] = {
            "point": describe([v[0] for v in reported]),
            "author_high_contamination_flags": sum(v[1] for v in reported),
            "missing": len(data) - len(reported),
        }
    paired = [(a[0], b[0]) for a, b in data if a is not None and b is not None]
    summary["paired_rows"] = len(paired)
    summary["median_paired_change_percentage_points_filtered_minus_original"] = (
        round(median(b - a for a, b in paired), 6) if paired else None
    )
    summary["both_missing"] = sum(a is None and b is None for a, b in data)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    p045, _ = southern(args.refs / "P045-table.xlsx")
    result = {
        "units": "Percentage of mitochondrial reads estimated as contaminating. P045 point and intervals are 100 times the complement of authenticity, with interval endpoints reversed.",
        "P045": p045, "P071": shimao(args.refs / "P071-table.xlsx"),
    }
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
