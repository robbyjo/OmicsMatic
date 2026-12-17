# SPDX-License-Identifier: GPL-3.0-or-later
"""Numerical controls for seqPattern's average profile, without upstream data."""

from collections import Counter
import csv
from dataclasses import dataclass
import hashlib
import math
import os
from pathlib import Path
import subprocess


@dataclass(frozen=True)
class Case:
    name: str
    length: int
    population: int
    curves: tuple
    sparse: tuple
    window: int | None = None
    up: int | None = None


# Odd length 9 rounds down, 11 rounds up. Keep the input series in a
# deliberately nonalphabetical order. All supplied positions are one-based.
CASES = (
    Case("default_even", 10, 4, (("Z", 3),),
         (("Z", 8, 1), ("Z", 1, 2), ("Z", 3, 1), ("Z", 5, 1))),
    Case("half_down", 9, 3, (("R", 1), ("L", 4)),
         (("L", 6, 2), ("R", 5, 3), ("R", 9, 1), ("L", 1, 2)), 1),
    Case("half_up", 11, 4, (("Z", 4), ("Empty", 3), ("A", 5)),
         (("A", 1, 1), ("Z", 8, 1), ("Z", 3, 1), ("Z", 1, 2),
          ("A", 7, 3), ("Z", 5, 1)), 3),
    Case("explicit_origin", 11, 4, (("B", 4),),
         (("B", 1, 2), ("B", 3, 1), ("B", 5, 1), ("B", 8, 1)), 3, 5),
    Case("partial_ten", 16, 4, (("Z", 4), ("A", 7), ("Q", 16)),
         (("Z", 13, 1), ("A", 1, 1), ("Z", 1, 1), ("Z", 10, 2),
          ("Z", 11, 1), ("A", 10, 2), ("Q", 1, 1)), 10),
    Case("ties", 14, 5, (("Y", 3), ("X", 3)),
         (("X", 1, 2), ("Y", 5, 3), ("X", 3, 1), ("Y", 12, 3),
          ("X", 10, 3)), 3, 9),
    Case("duplicates", 7, 7, (("K", 2),),
         (("K", 2, 2), ("K", 6, 1), ("K", 2, 3)), 3),
    Case("empty", 8, 5, (("Z", 1), ("A", 6)), (), 3),
    Case("wide", 8, 2, (("S", 2),), (("S", 7, 2), ("S", 1, 1)), 10, 2),
)

_HELPER_SHA = "e1ddf07d5571cb020fbca24c18592b2c24d870457635eaa01bcede7388554b7d"


def _require(ok, detail):
    if not ok:
        raise ValueError(f"seqPattern verification failed. {detail}")


def _write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def _read(path, header):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        _require(reader.fieldnames == header.split(), f"Unexpected header in {path.name}.")
        rows = list(reader)
    _require(all(None not in row and None not in row.values() for row in rows),
             f"Malformed row in {path.name}.")
    return rows


def _reference(source, root, rscript):
    helper = source / "PlottingFunctions.R"
    _require(hashlib.sha256(helper.read_bytes()).hexdigest() == _HELPER_SHA,
             "Unexpected PlottingFunctions.R digest.")
    for case in CASES:
        folder = root / case.name
        folder.mkdir()
        _write(folder / "sparse.tsv", "series position count", case.sparse)
        _write(folder / "curves.tsv", "series span", case.curves)
    _write(root / "cases.tsv", "name length population up window",
           ((c.name, c.length, c.population, c.up if c.up is not None else "NA", c.window or "NA")
            for c in CASES))
    script = Path(__file__).resolve().with_name("reference.R")
    result = subprocess.run([str(rscript), "--vanilla", str(script), str(helper), str(root)],
                            cwd=root, env=dict(os.environ, TMPDIR=str(root), LC_ALL="C", LANG="C"),
                            capture_output=True, text=True, errors="replace", timeout=90)
    if result.returncode:
        raise RuntimeError("seqPattern numerical reference failed. " + result.stderr[-1600:])


def _close(actual, expected, description):
    _require(math.isclose(float(actual), expected, abs_tol=1e-13, rel_tol=1e-12),
             f"{description} expected {expected}, obtained {actual}.")


def _expected(case, window):
    # Direct integer totals are independent of R's mean of per-slot fractions.
    counts = Counter()
    for key, position, count in case.sparse:
        counts[key, position] += count
    up = case.up if case.up is not None else round(case.length / 2)
    for series, span in case.curves:
        slots = case.length - span + 1
        for first in range(1, slots + 1, window):
            last = min(first + window - 1, slots)
            total = sum(counts[series, i] for i in range(first, last + 1))
            x = ((first - 1 - up) + (last - 1 - up)) / 2
            y = total / (case.population * (last - first + 1))
            yield series, first, last, total, x, y


def _compare(case, folder, output, dense):
    window = 1 if dense else case.window or 1
    numeric = list(_expected(case, window))
    reference = _read(folder / ("reference-dense.tsv" if dense else "reference-profile.tsv"),
                      "series midpoint frequency")
    if dense:
        actual = _read(output / "positions.tsv", "series position count frequency")
    else:
        actual = _read(output / "profile.tsv", "series start end midpoint count frequency")
    table = "positions" if dense else "profile"
    _require(len(reference) == len(numeric) == len(actual), f"{case.name} {table} row counts differ.")
    for index, (expected, r, java) in enumerate(zip(numeric, reference, actual, strict=True), 1):
        series, start, end, total, x, y = expected
        location = f"{case.name} {table} row {index}"
        _require(series == r["series"] == java["series"], f"{location} series order differs.")
        _require(int(java["count"]) == total, f"{location} count differs.")
        _close(r["midpoint"], x, location + " R midpoint")
        _close(r["frequency"], y, location + " R frequency")
        _close(java["frequency"], y, location + " Java frequency")
        _close(java["frequency"], float(r["frequency"]), location + " Java vs R")
        if dense:
            _require(int(java["position"]) == start, f"{location} raw position differs.")
        else:
            _require((int(java["start"]), int(java["end"])) == (start, end),
                     f"{location} bin bounds differ.")
            _close(java["midpoint"], float(r["midpoint"]), location + " Java vs R midpoint")
    return numeric


def _verify(case, folder, run):
    flags = ["--series", str(folder / "curves.tsv"), "--population", str(case.population),
             "--length", str(case.length)]
    if case.up is not None:
        flags.extend(("--up", str(case.up)))
    if case.window is not None:
        flags.extend(("--window", str(case.window)))
    output = run("average", folder / "sparse.tsv", *flags)
    positions = _compare(case, folder, output, True)
    profile = _compare(case, folder, output, False)
    frame, = _read(folder / "reference-frame.tsv", "x_min x_max y_min y_max")
    up = case.up if case.up is not None else round(case.length / 2)
    upper = 1.05 * max(row[-1] for row in profile)
    limits = (-up, case.length - up, 0, upper)
    for name, value in zip(("x_min", "x_max", "y_min", "y_max"), limits, strict=True):
        _close(frame[name], value, case.name + " nominal R " + name)
    duplicates = len(case.sparse) - len({(key, pos) for key, pos, _ in case.sparse})
    if duplicates:
        warnings = (output / "WARNINGS.md").read_text(encoding="utf-8").lower()
        _require("duplicate" in warnings or "repeated" in warnings, "No warning for repeated positions.")
    return {
        "series": len(case.curves), "positions": len(positions), "windows": len(profile),
        "counts": sum(row[3] for row in profile), "window": case.window or 1,
        "duplicate_rows": duplicates, "nominal_limits": list(limits),
    }


def controls(source, root, rscript, run):
    """Check each complete Java table against the R capture and independent arithmetic."""
    source, root = source.resolve(), root.resolve()
    _reference(source, root, rscript)
    return {case.name: _verify(case, root / case.name, run) for case in CASES}
