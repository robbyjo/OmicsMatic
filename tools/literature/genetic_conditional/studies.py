# SPDX-License-Identifier: GPL-3.0-or-later
"""Point estimates from published genetic correlations. No sampling V is imputed."""

import csv
from itertools import product
from math import isclose, isfinite, sqrt
from pathlib import Path
from statistics import mean

from openpyxl import load_workbook


def _rows(workbook, sheet, start, stop, columns):
    return list(workbook[sheet].iter_rows(min_row=start, max_row=stop,
                                         max_col=columns, values_only=True))


def _batch(folder, name, matrices, run):
    """Use a separate S for each comparison. Between-outcome rgs are unknown."""
    panels = folder / (name + ".tsv")
    with panels.open("x", encoding="utf-8", newline="") as f:
        manifest = csv.writer(f, delimiter="\t", lineterminator="\n")
        manifest.writerow(["panel", "covariance", "sampling"])
        for panel, matrix in matrices.items():
            labels = "ABC"[:len(matrix)]
            path = folder / (panel + "-S.tsv")
            with path.open("x", encoding="utf-8", newline="") as output:
                table = csv.writer(output, delimiter="\t", lineterminator="\n")
                table.writerow(["id", *labels])
                for label, values in zip(labels, matrix):
                    table.writerow([label, *values])
            manifest.writerow([panel, path.name, "NA"])
    values = {}
    for row in run(name, panels.resolve()):
        key = (row["panel"], row["statistic"], row["trait"], row["other"])
        if key in values or key[0] not in matrices:
            raise ValueError(f"Unexpected result key {key}")
        if any(row[col] != "NA" for col in ("se", "z", "p", "lower", "upper")):
            raise ValueError("Missing V must suppress inference")
        values[key] = row
    expected = sum(14 + 23 * (len(s) - 2) for s in matrices.values())
    if len(values) != expected:
        raise ValueError(f"Incomplete {name} output")

    def estimate(panel, statistic, trait="A", other="B", target="NA"):
        row = values[panel, statistic, trait, other]
        x = float(row["estimate"])
        if row["target"] != target or not isfinite(x):
            raise ValueError(f"Invalid {statistic} result for {panel}")
        return x

    return estimate


def _delta(errors):
    worst = max(errors, key=lambda key: abs(errors[key]))
    return {"count": len(errors), "mean_abs_error": mean(map(abs, errors.values())),
            "max_abs_error": abs(errors[worst]), "largest_discrepancy": worst,
            "computed_minus_reported_at_largest": errors[worst]}


def _p125(w, folder, run):
    early, late = "Early-onset MDD", "Late-onset MDD"
    pairs = _rows(w, "S8 Genetic correlations ", 6, 72, 3)
    if pairs[0][:2] != (early, late):
        raise ValueError("Check P125 S8 predictor order")
    r = pairs[0][2]
    rg = {(outcome, predictor): x for predictor, outcome, x in pairs[1:]}
    slopes = _rows(w, "S9 Genomic SEM", 4, 47, 5)
    published = {(outcome, predictor): beta for outcome, predictor, _, _, beta in slopes}
    targets = sorted({outcome for outcome, _ in published})
    if len(published) != 44 or len(targets) != 22 or len(rg) != 66:
        raise ValueError("Incomplete P125 table")
    matrices = {}
    for k, outcome in enumerate(targets):
        x, y = rg[outcome, early], rg[outcome, late]
        matrices[f"P125_{k+1:02}"] = [[1, r, x], [r, 1, y], [x, y, 1]]
    estimate = _batch(folder, "P125", matrices, run)
    errors = {}
    # Invert the normal equations rg_i = beta_i + r * beta_j. Intersect
    # constraints on the SAME r for all 44 reported slopes at S8 precision.
    half = 0.0005
    lo, hi = r - half, r + half
    for panel, outcome in zip(matrices, targets):
        for i, j, a, b in [(early, late, "A", "B"), (late, early, "B", "A")]:
            x, y = rg[outcome, i], rg[outcome, j]
            actual = estimate(panel, "beta", a, b, "C")
            if not isclose(actual, (x - r*y) / (1 - r*r), abs_tol=1e-12):
                raise ValueError(f"Unexpected P125 conditional slope for {outcome}, {i}")
            beta, other = published[outcome, i], published[outcome, j]
            errors[f"{outcome} / {i}"] = actual - beta
            lower, upper = sorted(((x - beta - half) / other, (x - beta + half) / other))
            lo, hi = max(lo, lower), min(hi, upper)
    return {"comparison": "S8 rounded rg versus S9 STD_Genotype", "targets": len(targets),
            "beta": _delta(errors), "input_predictor_rg": r,
            "joint_predictor_rg_interval_at_3_decimal_rounding": [lo, hi] if lo <= hi else None}


def _p140(w, folder, run):
    fields = "edu arts social business natural_sci ict engineering agri health services".split()
    names = ("Education", "Arts and humanities", "Social sciences, journalism and information",
             "Business, administration and law", "Natural sciences, mathematics and statistics",
             "Information and Communication Technologies (ICTs)",
             "Engineering, manufacturing and construction",
             "Agriculture, forestry, fisheries and veterinary", "Health and welfare", "Services")
    loadings = _rows(w, "Supplementary Table 7 GenSEM", 6, 89, 6)
    before = _rows(w, "Supplementary Table 8 rGsEA", 4, 13, 2)
    # A is the field of study, B is educational attainment (EA).
    matrices = {"P140_" + field: [[1, r], [r, 1]] for field, (_, r) in zip(fields, before)}
    estimate = _batch(folder, "P140", matrices, run)
    errors = {stat: {} for stat in ("adjustment_loading", "shared_loading",
                                    "standardized_residual_loading")}
    for k, (panel, field) in enumerate(zip(matrices, fields)):
        expected = [("EA", "=~", "EA4"), ("EA", "=~", field), (field.upper(), "=~", field)]
        for t, (stat, key) in enumerate(zip(errors, expected)):
            row = loadings[9*k + t]
            if row[:3] != key or before[k][0] != names[k]:
                raise ValueError(f"Check P140 field labels for {field}")
            errors[stat][field] = estimate(panel, stat) - row[5]
    return {"comparison": "Table 8 pre-adjustment rg versus Table 7 STD_Genotype",
            **{stat: _delta(delta) for stat, delta in errors.items()}}


def _r022(w, folder, run):
    rows = _rows(w, "Table S4 - rgen", 3, 8, 3)
    ea, cp = "Educational attainment", "Cognitive performance"
    comparisons = {}
    matrices = {}
    for key, i, j, label, adjust in [("EA", 0, 3, ea, cp), ("CP", 3, 0, cp, ea)]:
        if rows[i][:2] != (label, "GWAS meta-analysis") or rows[i+2][:2] != (
                label, "GWAS meta-analysis conditioning on " + adjust.lower()):
            raise ValueError(f"Check R022 Table S4 rows for {label}")
        x, y, z = rows[i][2], rows[j][2], rows[i+2][2]
        # Invert corr(NDC residualised on adjustment, external trait).
        implied = (x - z * sqrt(1 - y*y)) / y
        # Conservative interval for four-decimal rounding, allowing the
        # denominator and the residual scale to vary independently.
        bounds = [(v - .00005, v + .00005) for v in (x, y, z, y)]
        possible = [(a - c * sqrt(1 - d*d)) / b for a, b, c, d in product(*bounds)]
        comparisons[key] = {"implied_EA_CP_rg": implied,
                            "rounding_bounds": [min(possible), max(possible)],
                            "reported_residual_rg": z}
        # Hold out the opposite direction. A=NDC, B=label, C=adjust.
        matrices["R022_" + key] = [[1, x, y], [x, 1, implied], [y, implied, 1]]
    estimate = _batch(folder, "R022", matrices, run)
    for source, target in [("EA", "CP"), ("CP", "EA")]:
        value = estimate("R022_" + source, "residual_rg", target="C")
        entry = comparisons[target]
        entry["predicted_from_opposite_direction"] = value
        entry["computed_minus_reported"] = value - entry["reported_residual_rg"]
    return {"comparison": "Table S4 internal consistency only. EA-CP rg inferred, not observed.",
            **comparisons}


def studies(inputs: Path, folder: Path, run) -> dict:
    """The caller verifies the three original XLSX checksums before running."""
    results = {}
    for name, compare in [("P125", _p125), ("P140", _p140), ("R022", _r022)]:
        w = load_workbook(inputs / (name + ".xlsx"), read_only=True, data_only=True)
        try:
            results[name] = compare(w, folder, run)
        finally:
            w.close()
    return results
