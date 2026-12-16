"""Measure the eight GO bars and their axis in the source PDF for Figure 6d (P103)."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics

import pymupdf


GROUPS = {"Known in literature": "ddg2p", "Known in cohort": "dnw",
          "De novo novel": "denovo_novel", "Whole exome novel": "no-trios_novel"}


def measure(pdf, prepared, output):
    if hashlib.md5(pdf.read_bytes()).hexdigest() != "cb774ef7091c3f99a9cda31686776079":
        raise ValueError("Expected the P103 version 1 article PDF")
    with pymupdf.open(pdf) as doc:
        page = doc[6]
        drawings = page.get_drawings()
        spans = [s for block in page.get_text("dict")["blocks"] for line in block.get("lines", [])
                 for s in line["spans"]]
    labels = {s["text"]: s for s in spans if 320 < s["bbox"][1] < 357 and s["text"] in GROUPS}
    axes = {s["text"]: s for s in spans if 363 < s["bbox"][1] < 365 and s["text"] in ("0","1","2","3")}
    if len(labels) != 4 or len(axes) != 4:
        raise ValueError("Missing legend or axis labels")
    ticks = []
    for value in sorted(axes):
        box = axes[value]["bbox"]
        nearby = [d["rect"].x0 for d in drawings if abs(d["rect"].y0 - 360.26) < 0.1
                  and abs(d["rect"].height - 3.275) < 0.1 and d["rect"].width < 0.1
                  and box[0]-0.4 < d["rect"].x0 < box[2]+0.4]
        if value == "3" and not nearby:
            nearby = [d["rect"].x0 for d in drawings if d["rect"].width < 0.02
                      and d["rect"].height > 200 and abs(d["rect"].y1 - 363.085) < 0.1
                      and box[0] < d["rect"].x0 < box[2]]
        if len(nearby) != 1:
            raise ValueError(f"Ambiguous tick for {value}")
        ticks.append(nearby[0])
    units = (ticks[2] - ticks[0]) / 2
    if max(abs(x - ticks[0] - i * units) for i, x in enumerate(ticks[:3])) > 0.02 or abs(ticks[3] - ticks[0] - 3 * units) > 0.3:
        raise ValueError("Axis ticks are not uniformly spaced")
    centers = {s["text"]: (s["bbox"][1] + s["bbox"][3]) / 2 for s in spans
               if s["text"] in ("MF", "BP") and s["bbox"][0] > 400}
    if len(centers) != 2:
        raise ValueError("Missing the GO category labels")
    colors = {}
    for label, span in labels.items():
        rgb = span["color"]
        colors[GROUPS[label]] = tuple(((rgb >> shift) & 255) / 255 for shift in (16, 8, 0))
    scores = {}
    for category, center in centers.items():
        bars = [d for d in drawings if d["fill"] and abs(d["rect"].x0 - ticks[0]) < 0.02
                and abs(d["rect"].height - 5.49) < 0.03 and abs((d["rect"].y0 + d["rect"].y1)/2 - center) < 12]
        if len(bars) != 4:
            raise ValueError(f"Expected four {category} bars")
        for d in bars:
            # The literature group's grey text is darker than its bar. Match hue first.
            fill = d["fill"]
            group = min(colors, key=lambda name: math.dist(fill, colors[name]))
            key = (category, group)
            if key in scores:
                raise ValueError("Ambiguous bar color")
            scores[key] = (d["rect"].x1 - ticks[0]) / units
    with (prepared / "source-go-rows.tsv").open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    series = []
    for category, bucket in (("BP", "GOTERM_BP_4"), ("MF", "GOTERM_MF_2")):
        selected = [r for r in rows if r["Category"] == bucket and int(r["ddg2p_Count"]) > 223
                    and r["ddg2p_Benjamini"] and float(r["ddg2p_Benjamini"]) < 0.05]
        for group in GROUPS.values():
            # The workbook sometimes gives a zero count and an empty reported test.
            rates = [int(r[group + "_Count"]) / int(r[group + "_List Total"]) for r in selected]
            nondd = [int(r["nondd_Count"]) / int(r["nondd_List Total"]) for r in selected]
            point = math.log10(statistics.mean(rates) / statistics.mean(nondd))
            series.append(dict(category=category, group=group, terms=len(selected),
                               unscored_with_zero_count=sum(not r[group + "_PValue"] for r in selected),
                               figure_value=scores[category, group], log10_ratio_of_mean_term_frequencies=point))
    result = dict(software="PyMuPDF " + pymupdf.VersionBind, page=7, axis_ticks=ticks,
                  pdf_points_per_unit=units, series=series,
                  interpretation="The last column is a sensitivity calculation using the deposited counts. "
                                 "The public software release does not specify the figure's feature aggregation or bootstrap inputs.")
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pdf", type=Path)
    cli.add_argument("prepared", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    measure(args.pdf, args.prepared, args.output)
