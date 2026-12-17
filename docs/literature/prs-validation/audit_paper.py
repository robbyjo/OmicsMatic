# SPDX-License-Identifier: GPL-3.0-or-later
"""R037 aggregate audit. Read only public, hash-pinned documents in memory."""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.request import urlopen
from xml.etree import ElementTree

import numpy as np
from openpyxl import load_workbook
from PIL import Image


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/"
PLOT = ("https://raw.githubusercontent.com/TPMI-Taiwan/tpmi/"
        "4095899922ba9a49e1bf6727b55b6558a6ebac51/figures/plot_fig7_figS3_prs_external_validation.R")
SOURCES = {
    "article": (PMC+"PMC12675292.1.xml", "cb9ae711fa17bd989a5c40eafdbbf58b2e01632d50bdb8f04a3cc7c0d519fa42"),
    "pdf": (PMC+"PMC12675292.1.pdf", "e3f164fe49dda832fb6f1320edd0f8cdd3946acdb7cec129c98b6769ab5a5a63"),
    "tables": (PMC+"41586_2025_9350_MOESM3_ESM.xlsx", "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7"),
    "plot": (PLOT, "be41ce3dcadfa032ba166df024eeff20e5f203e264273880458f5ca4027dadab"),
}
METHODS = ["LDpred2", "Lassosum2", "PRS-CS", "SBayesR", "MegaPRS", "PRSmix+"]
CODES = ["185", "070.2", "250.2", "401", "274.1", "317.1", "174.1", "594.1", "365", "340"]
MIX = {"070.2", "250.2", "401", "274.1", "594.1"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fetch(key):
    url, expected = SOURCES[key]
    with urlopen(url, timeout=90) as f:
        data = f.read(24_000_000)
    require(sha256(data).hexdigest() == expected, f"unexpected {key} source hash")
    return data


def design():
    root = ElementTree.fromstring(fetch("article"))
    text = " ".join(" ".join(root.itertext()).split())
    # Remove inline XML element spacing before interpreting formulas and captions.
    plain = " ".join("".join(root.itertext()).split())
    require("10.1038/s41586-025-09350-y" in text, "wrong article")
    require("case size > 30" in plain, "caption threshold")
    require("0.520 (migraine) to 0.709 (gout)" in plain, "external range")
    require("265 PRS models" in plain and "105 dichotomized phecodes" in plain, "reported TPMI counts")
    require("validation set, n = 20,000" in plain and "Taiwan Biobank (green, n = 88,628)" in plain,
            "TPMI and TWB caption denominators")
    require("0.548 (glaucoma) to 0.712 (prostate cancer)" in plain and
            "0.557 (female breast cancer) to 0.634 (hypertension)" in plain, "TWB and UKB ranges")
    block = plain.split("assign the genetically inferred ancestral populations, including ")[1].split(".")[0]
    counts = {k: int(v.replace(",", "")) for k, v in re.findall(r"(\w+) \(n = ([0-9,]+)\)", block)}
    require(counts == dict(EAS=6895, EUR=152754, AFR=60964, AMR=32394, SAS=2334), "All of Us populations")
    require("Chinese as EAS (n = 1,572)" in plain and "self-reported EAS, n = 9,893" in plain,
            "UKB denominator discrepancy")
    script = fetch("plot").decode("utf8").split("## draw figure S3")[0]
    require("extval$Case>40" in script and "AUC-1.96*AUC.SE" in script and "AUC+1.96*AUC.SE" in script,
            "author threshold or uncertainty")
    require("c('TPMI','TWB')" in script and "se_auc(x[1], x[2], x[3])" in script, "SE inputs")
    traits = re.findall(r"'([^']+)'", script.split("extval$Phenotype = factor")[1].splitlines()[0])
    require(len(traits) == 10, "plot order")
    return traits, {
        "all_of_us_population_n": counts,
        "tpmi_validation_n": 20000, "twb_n": 88628,
        "ukb_eas_methods_and_figure_n": 1572, "ukb_eas_results_n": 9893,
        "case_count_strictly_greater_than": {"caption": 30, "plot_script": 40},
        "script_interval": "AUC +/- 1.96 * SE",
        "script_recomputes_se_for": ["TPMI", "TWB"],
    }


def tables(traits):
    wb = load_workbook(BytesIO(fetch("tables")), read_only=True, data_only=True)
    auc, quantitative, significant = {}, {}, {}
    try:
        for i, method in enumerate(METHODS, start=9):
            rows = iter(wb[f"Table.S{i}"].values)
            require(method in next(rows)[0], f"table S{i} title")
            metric = next(rows)
            header = next(rows)
            code = header.index("Phecode/abbr.")
            a, r = metric.index("AUC"), metric.index("r2")
            require(header[a:a+6] == ("PRS", "PRS.SE", "PRS+sex+age+array", "PRS+sex+age+array.SE",
                                      "PRS+sex+age+array+PC", "PRS+sex+age+array+PC.SE"), "AUC columns")
            require(header[r:r+2] == ("PRS", "PRS.p-value"), "R2 columns")
            scores, real, passed = {}, {}, 0
            for row in rows:
                k = row[code]
                if k is None:
                    continue
                require(k not in scores and k not in real, f"duplicate {k} in {method}")
                if row[a] is None:
                    real[k] = row[r]
                    continue
                require(all(0 <= row[j] <= 1 and row[j+1] >= 0 for j in (a, a+2, a+4)), f"AUC values {method} {k}")
                scores[k] = (row[a], row[a+1], row[code+1])
                # The workbook has a PRS-only R2 significance column, not an AUC p-value.
                p = row[r+1]
                if row[a] > 0.55 and float(str(p).lstrip("<")) < 0.05:
                    passed += 1
            expected = (44, 13) if i == 14 else (265, 24)
            require((len(scores), len(real)) == expected, f"denominators S{i}")
            auc[method], quantitative[method], significant[method] = scores, real, passed
    finally:
        wb.close()
    single = METHODS[:5]
    ld = auc["LDpred2"]
    require(all(auc[m].keys() == ld.keys() for m in single), "missing head-to-head comparisons")
    wins = Counter()
    for k in ld:
        best = max(auc[m][k][0] for m in single)
        winners = [m for m in single if auc[m][k][0] == best]
        require(len(winners) == 1, "tied maximum")
        wins[winners[0]] += 1
    require([wins[m] for m in single] == [139, 29, 47, 33, 17], "single-trait ranking")
    require(significant["LDpred2"] == 105 and sum(v[0] > 0.55 for v in ld.values()) == 105,
            "reported LDpred2 count")
    real = quantitative["LDpred2"]
    require(min(real, key=real.get) == "AST" and max(real, key=real.get) == "HT", "quantitative bounds")
    require(round(real["AST"], 3) == 0.028 and round(real["HT"], 3) == 0.227, "quantitative range")
    ref = [auc["PRSmix+" if k in MIX else "LDpred2"][k] for k in CODES]
    require([v[2] for v in ref] == traits, "workbook codes vs plot labels")
    return ref, {
        "binary_count": {m: len(auc[m]) for m in METHODS},
        "quantitative_count": {m: len(quantitative[m]) for m in METHODS},
        "highest_unadjusted_auc_count": dict(wins),
        "ldpred2_auc_above_0_55_and_prs_r2_p_below_0_05": significant["LDpred2"],
        "ldpred2_binary_auc_range": [min(ld.values())[0], max(ld.values())[0]],
        "ldpred2_quantitative_r2_extremes": {"AST": real["AST"], "HT": real["HT"]},
    }


def spans(xs):
    return [(int(run[0]), int(run[-1])) for run in np.split(xs, np.flatnonzero(np.diff(xs) > 1)+1) if run.size]


def figure(traits, ref):
    # Extended Data Fig. 7 is a raster, not a vector table. These offsets and
    # colors apply exclusively to the PDF and JPEG digests checked here.
    pdf = fetch("pdf")
    start = pdf.index(b"563 0 obj")
    off = pdf.index(b"stream\r\n", start)+8
    photo = pdf[off:off+296013]
    digest = sha256(photo).hexdigest()
    require(digest == "e17d3a6b7c9fcf29bb54caddac12a5d65c5abdf77c6e46d72fc82c34abd4c639", "figure digest")
    with Image.open(BytesIO(photo)) as pic:
        require(pic.size == (3661, 2486) and pic.mode == "RGB", "figure geometry")
        red, green, blue = np.asarray(pic, dtype=np.int16).transpose(2, 0, 1)
    ticks = spans(np.where((red[630:1860, 207:221] < 110).sum(axis=1) > 9)[0]+630)
    require(len(ticks) == 4, "axis")
    centers = [(a+b)/2 for a, b in ticks]  # y axis labels, top to bottom, 0.8 down to 0.5
    scale = (centers[-1]-centers[0])/0.3

    def value(y):
        return 0.5 + (centers[-1]-y)/scale

    require(all(abs(value(y)-(0.8-0.1*i)) < 0.0003 for i, y in enumerate(centers)), "tick linearity")
    masks = {"TPMI": (red > green+40) & (red > blue+40),
             "TWB": (green > red+6) & (green > blue+40),
             "UKB": (green > red+40) & (blue > red+40),
             "All_of_Us": (red > green+18) & (blue > red+12)}
    panels = {"TPMI": list(range(10)), "TWB": list(range(10)), "UKB": [2, 3, 6], "All_of_Us": list(range(1, 10))}
    points = {}
    for cohort, mask in masks.items():
        # Identify the tall colored 95% CI bars. Exclude legend, labels and
        # narrow stray pixels at the edges of symbols. Each panel has the
        # TPMI-derived circle first and the UKB-derived triangle second.
        mask[:620] = False
        mask[2050:] = False
        bars = [(x+y)//2 for x, y in spans(np.where(mask.sum(axis=0) > 38)[0]) if y-x >= 5]
        require(len(bars) == 2*len(panels[cohort]), f"{cohort} error bar count")
        pairs = {}
        for j, x in enumerate(bars):
            panel = panels[cohort][j//2]
            require(225+346.7*panel <= x < 529+346.7*panel, f"{cohort} panel alignment")
            yy = np.where(mask[:, x-2:x+3].sum(axis=1) > 1)[0]
            # JPEG compression weakens some purple rows. Allow at most three
            # missing rows over a bar and at most one percent missing overall.
            span = int(yy[-1]-yy[0])+1
            require(span-yy.size <= min(3, 0.01*span), f"{cohort} continuous CI")
            lo, hi = value(int(yy[-1])), value(int(yy[0]))
            pairs.setdefault(traits[panel], []).append(((hi+lo)/2, lo, hi))
        points[cohort] = pairs
    # Estimate the raster error against TPMI values with known unrounded AUC and SE.
    residuals, se_errors = [], []
    for i, (auc, se, trait) in enumerate(ref):
        est, lo, hi = points["TPMI"][trait][0]
        residuals.append(abs(auc-est))
        se_errors.append(abs(se-(hi-lo)/3.92))
    require(max(residuals) < 0.001 and max(se_errors) < 0.001, "TPMI calibration")
    ranges = {}
    for cohort, pairs in points.items():
        low = min(pairs, key=lambda t: pairs[t][0][0])
        high = max(pairs, key=lambda t: pairs[t][0][0])
        ranges[cohort] = [[t, round(pairs[t][0][0], 4)] for t in (low, high)]
    for cohort, target in [("TWB", (0.548, 0.712)), ("UKB", (0.557, 0.634))]:
        require(all(abs(pair[1]-reported) < 0.001 for pair, reported in zip(ranges[cohort], target)),
                f"{cohort} numeric range")
    aou = points["All_of_Us"]
    require(ranges["All_of_Us"] == [["Migraine", round(aou["Migraine"][0][0], 4)],
                                    ["Gout", round(aou["Gout"][0][0], 4)]], "AoU extremes")
    require(abs(aou["Migraine"][0][0]-0.520) < 0.001 and abs(aou["Gout"][0][0]-0.709) < 0.001, "AoU range")

    def compare(pair):
        delta = pair[0][0]-pair[1][0]
        return "unresolved" if abs(delta) <= 0.002 else ("TPMI" if delta > 0 else "UKB")

    by_trait = {}
    for trait, pair in aou.items():
        by_trait[trait] = {
            "TPMI_derived_auc_lower_upper": [round(v, 4) for v in pair[0]],
            "UKB_derived_auc_lower_upper": [round(v, 4) for v in pair[1]],
            "higher_point_estimate": compare(pair),
        }
    rank = Counter(compare(pair) for pair in aou.values())
    require(rank == {"TPMI": 6, "UKB": 2, "unresolved": 1}, "AoU plotted directions")
    return {
        "jpeg_sha256": digest, "axis_tick_y_pixels": centers,
        "tpmi_calibration": {"matched_traits": len(ref), "maximum_absolute_auc_error": max(residuals),
                             "maximum_absolute_se_error": max(se_errors)},
        "plotted_phenotype_pairs": {k: len(v) for k, v in points.items()},
        "approximate_tpmi_model_extremes": ranges,
        "approximate_all_of_us": by_trait, "all_of_us_direction_counts": dict(rank),
        "direction_rule": "Absolute AUC gaps <=0.002 unresolved. Descriptive only, no significance test.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out requires a new file")
    traits, study = design()
    ref, workbook = tables(traits)
    plot = figure(traits, ref)
    report = {
        "doi": "10.1038/s41586-025-09350-y", "scope": "published aggregates only",
        "sources": {k: {"url": v[0], "sha256": v[1]} for k, v in SOURCES.items()},
        "study": study, "supplement": workbook, "extended_data_figure_7": plot,
        "limitations": [
            "Figure readings are approximate raster measurements. The external model CSV was unavailable.",
            "Cohort populations are not per-phenotype denominators. Case and control counts cannot be verified.",
            "The caption and plot source disagree on the case threshold. The UKB EAS sample sizes also conflict.",
            "TWB text names glaucoma as minimum. The plot suggests migraine (~0.548) versus glaucoma (~0.550).",
            "No participant data, genetic scoring or independent cohort reanalysis.",
        ],
    }
    with args.out.open("x", encoding="utf8") as output:
        json.dump(report, output, indent=2, sort_keys=True, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
