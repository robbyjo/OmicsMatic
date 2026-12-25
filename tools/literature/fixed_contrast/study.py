"""Published aggregate controls for R023 (doi:10.1038/s41586-026-11039-9).

Only S10c reports the logistic T2D fixed-effect covariance. The remaining
Figure 3b predictions are checked as point estimates, without back-solving
any covariance from the published outcomes.
"""
import csv
import hashlib
import io
import math
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC7619614.2/"
PINS = {
    "41586_2026_11039_MOESM3_ESM.xlsx": "cf32ea3c0ed608e4dcc4b622b460feba2179a64b5865b98310a3df6920903dd4",
    "41586_2026_11039_MOESM6_ESM.xlsx": "91250213e31bdc34a97de8ebd16d346d0127a978849706cc8c36ed6e1e3294e9",
}
# Extended Data Table 3, full multi-offspring sample. One vote per family.
MEAN_SIZE = 38274 / 16187
RATIOS = {"IAM": 0.014, "AFR": 0.064, "EAS": 0.227}
HEADER = ("id", "beta_within", "se_within", "beta_between", "se_between",
          "covariance", "mean_size", "lambda", "observed", "se_observed")


def _read(path, sheets):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != PINS[path.name]:
        raise ValueError(f"Restore the original R023 workbook from {BASE}{path.name}")
    # Read only stored cells of these two hash-pinned workbooks. No Excel runtime.
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        root = ET.fromstring(book.read("xl/workbook.xml"))
        names = [s.get("name") for s in root.findall(".//{*}sheet")]
        tables = {}
        for name in sheets:
            index = names.index(name) + 1
            xml = ET.fromstring(book.read(f"xl/worksheets/sheet{index}.xml"))
            cells = tables[name] = {}
            for cell in xml.findall(".//{*}row/{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    cells[cell.get("r")] = (strings[int(value)] if cell.get("t") == "s" else value).strip()
    return tables


def _effect_rows(population, family, trait):
    """Resolve just the published four-level EA and primary logistic T2D models."""
    if trait == "T2D#":
        if family["A34"] != "T2D" or family["B37"] != "Mixed model logistic regression**":
            raise ValueError("Check the primary S4 logistic block")
        within = 38
    else:
        label = "Educational attainment (4-level)" if trait == "EA" else trait
        within, = [i for i in range(4, 34, 2) if family[f"A{i}"] == label]
    if family[f"B{within}"] != "within-family effect" or family[f"B{within+1}"] != "between-family effect":
        raise ValueError(f"Check the within and between rows for {trait}")
    observed = "EA (4-level)" if trait == "EA" else trait
    pop, = [i for i in range(4, 22) if population[f"A{i}"] == observed]
    return pop, within


def _uncertainty(matrix, panel, c, se_w, se_b, target):
    """Use the S10c upper triangle for consistency with lme4/r023_paper.R."""
    column_w, column_b, row = {"IAM": ("E", "F", 21), "AFR": ("G", "H", 23), "EAS": ("I", "J", 25)}[panel]
    if "logistic" not in matrix["A16"]:
        raise ValueError("Expected the S10c logistic covariance block")
    for col, i, term in [(column_w, row, "within"), (column_b, row + 1, "between")]:
        if matrix[f"A{i}"] != f"{panel} {term}-family effect" or matrix[col + "17"] != matrix[f"A{i}"]:
            raise ValueError(f"Check the S10c covariance labels for {panel}")
    upper, lower = f"{column_b}{row}", f"{column_w}{row+1}"
    covariance, transpose = float(matrix[upper]), float(matrix[lower])
    var_w, var_b = float(matrix[f"{column_w}{row}"]), float(matrix[f"{column_b}{row+1}"])
    # Rounding the S4 SEs to hundredths can strongly affect this near-cancelling sum.
    s4_se = math.sqrt(se_w**2 + c*c*se_b**2 + 2*c*covariance)
    s10_se = math.sqrt(var_w + c*c*var_b + 2*c*covariance)
    return {
        "s10_upper_cell": upper, "covariance": covariance,
        "s10_lower_cell": lower, "transpose": transpose, "upper_minus_lower": covariance - transpose,
        "s4_se_within": se_w, "s4_se_between": se_b, "s10_var_within": var_w, "s10_var_between": var_b,
        "se_using_s4": s4_se, "s4_se_minus_figure": s4_se - target,
        "se_using_s10_diagonal": s10_se, "s10_se_minus_figure": s10_se - target,
    }


def study(sources: Path, out: Path) -> dict:
    """Write a fresh family.tsv and return the full-precision aggregate discrepancies."""
    supplements, figure = PINS
    tables = _read(sources / supplements, ("ST3", "ST4", "ST10"))
    s3, s4 = tables["ST3"], tables["ST4"]
    fig = _read(sources / figure, ("Fig.3b",))["Fig.3b"]
    rows, targets, uncertainty, estimates = [], {}, {}, []
    for i in range(2, 47):
        panel, trait = fig[f"A{i}"], fig[f"B{i}"]
        pop, within = _effect_rows(s3, s4, trait)
        observed, observed_se = {"IAM": "BC", "AFR": "EF", "EAS": "HI"}[panel]
        beta, se = {"IAM": "CD", "AFR": "FG", "EAS": "IJ"}[panel]
        if s3[observed + "2"] != panel or s4[beta + "2"] != panel:
            raise ValueError("Check the S3 and S4 panel order")
        obs, obs_se = float(s3[f"{observed}{pop}"]), float(s3[f"{observed_se}{pop}"])
        if obs != float(fig[f"E{i}"]) or obs_se != float(fig[f"F{i}"]):
            raise ValueError(f"Figure 3b observed values differ from S3 for {panel} {trait}")
        bw, bb = float(s4[f"{beta}{within}"]), float(s4[f"{beta}{within+1}"])
        ratio = RATIOS[panel]
        c = (MEAN_SIZE + ratio) / (MEAN_SIZE * (1 + ratio))
        estimate = bw + c * bb
        target = float(fig[f"C{i}"])
        estimates.append(dict(panel=panel, trait=trait, figure_row=i, s3_row=pop, s4_within_row=within,
                              beta_within=bw, beta_between=bb,
                              estimate=estimate, published=target, difference=estimate - target))
        if trait == "T2D#":
            sw, sb = float(s4[f"{se}{within}"]), float(s4[f"{se}{within+1}"])
            target_se = float(fig[f"D{i}"])
            targets[panel] = {"estimate": target, "se": target_se}
            info = _uncertainty(tables["ST10"], panel, c, sw, sb, target_se)
            uncertainty[panel] = info
            rows.append((panel, bw, sw, bb, sb, info["covariance"], MEAN_SIZE, ratio, obs, obs_se))
    if set(targets) != set(RATIOS) or len(rows) != 3 or len({(r["panel"], r["trait"]) for r in estimates}) != 45:
        raise ValueError("Expected 45 distinct panel and trait pairs including three primary T2D estimates")
    with (out / "family.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    return {
        "workbooks": {name: {"url": BASE + name, "sha256": sha} for name, sha in PINS.items()},
        "lambda_source": "Extended Data Table 3, 16187 families with at least two offspring",
        "lambda": RATIOS, "mean_size": MEAN_SIZE, "observed_pairs_matching_s3": len(estimates),
        "targets": targets, "uncertainty": uncertainty, "point_estimates": estimates,
        "max_abs_other_42": max(abs(r["difference"]) for r in estimates if r["trait"] != "T2D#"),
        "max_abs_t2d": max(abs(r["difference"]) for r in estimates if r["trait"] == "T2D#"),
        "scope": "family.tsv uses the rounded S4 SEs and upper S10c covariance. The more precise S10c diagonal "
                 "is a separate sensitivity check. Standard errors for 42 other predictions are not reconstructed.",
    }
