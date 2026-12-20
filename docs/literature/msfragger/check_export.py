# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks of the two uncompressed human MSFragger assignment exports."""
import csv
import hashlib
import itertools
import math
import re
from pathlib import Path


_FIELDS = ("rows exported_ions reported_ions count_disagreements b_ions y_ions direct_scores "
           "missing_b missing_y no_match within_bounds outside_bounds localized localization_disagreements").split()
_EXPECTED = {
    "11c3fb6221b2eb1dce61e3dc939668010cf9eb72a3ecc3e89b7165596884c8b8":
        (158013, 989094, 1115821, 62061, 433060, 556034, 146018, 10533, 1462, 0, 156119, 1894, 149845, 0),
    "1287d5f4a45b1edb22cffd63b994ccf43650ad3c281b437769a5c68c554cf90e":
        (29599, 109410, 132854, 15115, 37793, 71617, 23179, 5905, 515, 0, 29433, 166, 28660, 0),
}
_OUTPUT = ("scannum charge hit_rank peptide num_matched_ions exported_ions count_agrees b_count y_count "
           "b_intensity y_intensity direct_status direct_score empirical_score empirical_low empirical_high "
           "reference_field reference_score within_bounds hyperscore score_without_delta_mass "
           "best_score_with_delta_mass localization_max localization_agrees").split()
_ION = re.compile(r"(nterm|cterm)([1-9]\d*)\^([1-9]\d*)")
_INTENSITY = re.compile(r"\d+\.\d\d")


def _sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _require(ok, reason):
    if not ok:
        raise ValueError(reason)


def _rows(file):
    with file.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = next(reader, [])
        _require(names and len(names) == len(set(names)), "Missing or duplicate headers")
        if file.name == "export.tsv":
            _require(names == _OUTPUT, "Unexpected export.tsv columns")
        for values in reader:
            yield dict(zip(names, values, strict=True))


def _series(row):
    # Work in integer hundredths so the half-step interval has no accumulated summation error.
    labels = row["fragments"].split(";")
    values = row["fragment_intensities"].split(";")
    _require(labels.pop() == values.pop() == "" and len(labels) == len(set(labels)), "Invalid annotation lists")
    b, y = [], []
    for label, value in zip(labels, values, strict=True):
        match = _ION.fullmatch(label)
        _require(match and int(match[2]) < len(row["peptide"]) and int(match[3]) <= int(row["charge"]),
                 "Invalid ordinal or charge")
        _require(_INTENSITY.fullmatch(value), "Intensity is not a hundredth")
        cents = int(value.replace(".", ""))
        _require(cents > 0, "Nonpositive intensity")
        (b if match[1] == "nterm" else y).append(cents)
    return b, y


def _calculate(row, totals):
    b, y = _series(row)
    nb, ny = len(b), len(y)
    ib, iy = sum(b), sum(y)
    n = nb + ny
    reported = int(row["num_matched_ions"])
    status = ("NO_MATCH" if not n else "MISSING_B" if not b else "MISSING_Y" if not y else "OK")
    factorial = math.factorial(nb) * math.factorial(ny)
    direct = math.log(factorial * ib * iy / 10000) if ib and iy else ""

    def empirical(delta):
        # delta = +/-1 half-cent per value. All deposited intensities are at least one cent.
        b_units = max(200, 2 * ib + delta * nb)
        y_units = max(200, 2 * iy + delta * ny)
        return math.log(factorial * b_units * y_units / 40000)

    low, center, high = [empirical(d) for d in (-1, 0, 1)]
    localized = bool(row["score_without_delta_mass"])
    hyper = float(row["hyperscore"])
    reference = "score_without_delta_mass" if localized else "hyperscore"
    ref = float(row[reference])
    tol = 1e-5 if localized else 0.00101
    within = low - tol <= ref <= high + tol
    maximum = max(ref, float(row["best_score_with_delta_mass"])) if localized else ""
    agreed = abs(maximum - hyper) <= 0.00101 if localized else ""

    totals["rows"] += 1
    totals["exported_ions"] += n
    totals["reported_ions"] += reported
    totals["count_disagreements"] += n != reported
    totals["b_ions"] += nb
    totals["y_ions"] += ny
    totals["direct_scores" if status == "OK" else status.lower()] += 1
    totals["within_bounds" if within else "outside_bounds"] += 1
    totals["localized"] += localized
    totals["localization_disagreements"] += localized and not agreed

    return (row["scannum"], row["charge"], row["hit_rank"], row["peptide"], row["num_matched_ions"],
            n, n == reported, nb, ny, ib / 100, iy / 100, status, direct, center, low, high, reference, ref, within,
            row["hyperscore"], row["score_without_delta_mass"], row["best_score_with_delta_mass"], maximum, agreed)


def check(input_path, output_dir):
    """Recompute every output row in source order, including discrepant and missing-series cases."""
    source = Path(input_path)
    folder = Path(output_dir)
    digest = _sha(source)
    _require(digest in _EXPECTED, "Restore an exact study TSV for the export comparison")
    out = folder / "export.tsv"
    summary = folder / "summary.tsv"
    totals = dict.fromkeys(_FIELDS, 0)
    worst = 0.0
    seen = set()
    for i, pair in enumerate(itertools.zip_longest(_rows(source), _rows(out)), 2):
        raw, actual = pair
        _require(raw is not None and actual is not None, "Export row count differs")
        key = raw["scannum"], raw["charge"], raw["hit_rank"]
        _require(key not in seen, "Duplicate scan, charge and hit rank")
        seen.add(key)
        for name, value in zip(_OUTPUT, _calculate(raw, totals), strict=True):
            field = actual[name]
            if isinstance(value, float):
                error = abs(float(field) - value)
                _require(error <= 1e-8, f"Line {i} numeric mismatch in {name}")
                worst = max(worst, error)
            else:
                expected = str(value).lower() if isinstance(value, bool) else str(value)
                _require(field == expected, f"Line {i} mismatch in {name}")
    _require(tuple(totals[name] for name in _FIELDS) == _EXPECTED[digest], "Unexpected study control totals")
    reported = {}
    for row in _rows(summary):
        _require("metric" in row and "value" in row and row["metric"] not in reported, "Malformed summary.tsv")
        reported[row["metric"]] = row["value"]
    for name, value in totals.items():
        _require(reported.get(name) == str(value), f"Summary mismatch in {name}")
    return {"status": "PASS", "input_sha256": digest, "totals": totals, "max_abs_error": worst,
            "output_sha256": {out.name: _sha(out), summary.name: _sha(summary)}}
