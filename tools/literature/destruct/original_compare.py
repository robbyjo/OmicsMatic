"""Compare a real DeStruct joint call to an independent, published Mondrian test result."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

BREAKEND = ("chromosome_1", "strand_1", "position_1", "chromosome_2", "strand_2", "position_2")


def read_table(path, header=True):
    raw = path.read_bytes()
    reader = csv.reader(io.StringIO(raw.decode("utf-8")), delimiter="\t")
    columns = next(reader) if header else []
    rows = list(reader)
    size = len(columns) if columns else 8
    if not all(len(row) == size for row in rows):
        raise ValueError(f"Unexpected row width in {path}")
    result = {
        "rows": len(rows),
        "columns": columns,
        "width": size,
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
    }
    return columns, rows, result


def keyed(rows, indices):
    result = {}
    for row in rows:
        key = tuple(row[i] for i in indices)
        if key in result:
            raise ValueError("Non-unique comparison key")
        result[key] = row
    return result


def report_keys(a, b, columns):
    shared = a.keys() & b.keys()
    return {
        "shared_keys": len(shared),
        "original_only_keys": len(a.keys() - b.keys()),
        "deposited_only_keys": len(b.keys() - a.keys()),
        "identical_rows_on_shared_keys": sum(a[k] == b[k] for k in shared),
        "changed_fields_on_shared_keys": {
            name: n for i, name in enumerate(columns)
            if (n := sum(a[k][i] != b[k][i] for k in shared))
        },
    }


def compare_table(direct, published, kind):
    columns, a, original = read_table(direct, header=kind != "reads")
    other, b, deposited = read_table(published, header=kind != "reads")
    if columns != other:
        raise ValueError(f"Different column schemas: {columns} / {other}")
    intersection = Counter(map(tuple, a)) & Counter(map(tuple, b))
    result = {
        "original": original, "deposited": deposited, "same_rows_in_order": a == b,
        "shared_exact_rows_counting_multiplicities": sum(intersection.values()),
    }
    if kind == "breakpoints":
        idx = [columns.index(name) for name in BREAKEND]
        original_calls, published_calls = keyed(a, idx), keyed(b, idx)
        result["by_ordered_breakend_pair"] = report_keys(original_calls, published_calls, columns)
        scores = {}
        for name in ["mate_score", "log_likelihood", "log_cdf"]:
            i = columns.index(name)
            differences = [
                abs(float(original_calls[k][i]) - float(published_calls[k][i]))
                for k in original_calls.keys() & published_calls.keys()
            ]
            scores[name] = {
                "compared": len(differences), "maximum_absolute_difference": max(differences, default=None),
                "numerically_different": sum(x != 0.0 for x in differences),
            }
        result["paired_score_differences"] = scores
        for name, rows in [("original", a), ("deposited", b)]:
            result[name]["types"] = dict(sorted(Counter(row[columns.index("type")] for row in rows).items()))
    elif kind == "libraries":
        library = "library" if "library" in columns else "library_id"
        idx = [columns.index(name) for name in ["prediction_id", library]]
        result["by_prediction_and_library"] = report_keys(keyed(a, idx), keyed(b, idx), columns)
        for name, rows in [("original", a), ("deposited", b)]:
            result[name]["library_rows"] = dict(sorted(Counter(row[columns.index(library)] for row in rows).items()))
    else:
        names = ["prediction_id", "library_id", "fragment_id", "read_end", "sequence", "quality", "comment", "filtered"]
        first, second = keyed(a, range(4)), keyed(b, range(4))
        result["by_prediction_library_fragment_end"] = report_keys(first, second, names)
        result["shared_read_keys_same_order"] = list(first) == list(second)
        result["comments_with_added_cell_barcode_suffix"] = sum(
            first[k][6] == second[k][6] + ":CB_SA123" for k in first.keys() & second.keys()
        )
        for name, rows in [("original", a), ("deposited", b)]:
            result[name]["numeric_library_rows"] = dict(sorted(Counter(row[1] for row in rows).items()))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", required=True, type=Path,
                        help="Contains breakpoints.tsv, libraries.tsv and reads.tsv")
    parser.add_argument("--published", required=True, type=Path,
                        help="Extracted upstream breakpoint_testdata directory")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    names = {"breakpoints": "breakpoint_table", "libraries": "breakpoint_library_table",
             "reads": "breakpoint_read_table"}
    result = {
        kind: compare_table(args.direct / (kind + ".tsv"), args.published / ("SA123_" + stem + ".csv"), kind)
        for kind, stem in names.items()
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
