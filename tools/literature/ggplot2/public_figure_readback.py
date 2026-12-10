"""Measure published P073 vector counts and P114 raster box hinges."""
import argparse
import csv
import hashlib
import io
import itertools
import json
from collections import defaultdict
from pathlib import Path

import pymupdf
from PIL import Image

SOURCE = {
    "p073.pdf": "aed48e6c50f8ea77b1a67b5a745d14853e4448838a2ff3eb50f93639781a4348",
    "p114.pdf": "5c95346bc720d19be756179d6e9427acf69dde1af2bfe86239a972882884a098",
}
# Figure 3a x axis labels in publication order, using the workbook spellings.
CELLS = ["Naive CD4+ T", "cm CD4+ T", "CD16+ NK", "CD14+ Monocyte", "Naive CD8+ T",
         "GZMBhi CD8+ T", "CD16+ Monocyte", "GZMKhi CD8+ T", "em CD4+ T", "IGHMlo memory B",
         "Naive B", "cDC2", "MAIT", "Treg", "IGHMhi memory B", "GZMKhi gdT", "cyt CD4+ T",
         "GZMBhi gdT", "CD56+ NK"]
COLORS = [(0.68, 0.85, 0.90), (0.76, 0.91, 0.97), (0.70, 0.87, 0.93),
          (0.61, 0.75, 0.80), (0.41, 0.52, 0.55)]
BINS = ["1", "2", "3", "4", ">=5"]


def save(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def read_splicing(pdf, out):
    ticks, dots, bars = [], [], defaultdict(dict)
    for shape in pdf[5].get_drawings():
        left, top, right, bottom = shape["rect"]
        color = tuple(round(c, 2) for c in (shape["fill"] or ()))
        center = round((left + right) / 2, 1)
        if not color and 280 < left < 282 and 3 < right-left < 4 and top == bottom and 60 < top < 190:
            ticks.append(top)
        if color == (0.93, 0.11, 0.14) and 70 < left < 280 and 60 < top < 188 and 2.3 < right-left < 2.5:
            dots.append((center, (top+bottom)/2))
        if 70 < left < 280 and 60 < top < 188 and bottom <= 188 and 9.84 < right-left < 9.91:
            if color not in COLORS or color in bars[center]:
                raise ValueError("Unexpected Figure 3a rectangle")
            bars[center][color] = (top, bottom)
    ticks.sort(reverse=True)
    if len(ticks) != 6 or len(bars) != len(CELLS) or sorted(bars) != sorted(x for x, _ in dots):
        raise ValueError("Incomplete Figure 3a axes or plotted groups")
    units = 1500 / (ticks[0] - ticks[-1])
    if max(abs((ticks[0]-t)*units-300*i) for i,t in enumerate(ticks)) > 0.15:
        raise ValueError("Right axis deviates from the printed 300-gene tick spacing")
    results, max_point, max_bin = [], 0., 0.
    for cell, (x, y) in zip(CELLS, sorted(dots)):
        count_real = (ticks[0]-y)*units
        total = round(count_real)
        intervals = bars[x]
        top = min(v[0] for v in intervals.values())
        bottom = max(v[1] for v in intervals.values())
        estimates = [(intervals[c][1]-intervals[c][0])/(bottom-top)*total if c in intervals else 0. for c in COLORS]
        integers = [round(v) for v in estimates]
        if sum(integers) != total:
            raise ValueError(f"Rounded bin counts do not sum to the point for {cell}")
        max_point = max(max_point, abs(count_real-total))
        max_bin = max(max_bin, *(abs(v-n) for n,v in zip(integers,estimates)))
        for category, n, v in zip(BINS, integers, estimates):
            results.append((cell, category, n, total, v, count_real))
    if max_point > 0.2 or max_bin > 0.3:
        raise ValueError("An integer count cannot be resolved at the figure precision")
    save(out/"p073-figure-counts.tsv", ["cell","category","count","total","from_height","from_point"], results)
    return {"page":6,"axis_tick_y_pt":ticks,"printed_ticks":list(range(0,1501,300)),
            "cells":len(dots),"positive_rectangles":sum(map(len,bars.values())),
            "max_distance_from_integer_point":max_point,"max_distance_from_integer_bin":max_bin,
            "input_kind":"Integer totals and multiplicities measured from the printed vector figure."}


def stroke_centers(image, x, halfwidth):
    ys = [y for y in range(135, 940) if
          sum(min(image.getpixel((xx, y))) < 180 for xx in range(x-halfwidth,x+halfwidth+1)) > 1.7*halfwidth]
    runs = ([row for _,row in group] for _,group in itertools.groupby(enumerate(ys), lambda t:t[1]-t[0]))
    return [(r[0]+r[-1])/2 for r in runs]


def read_cnv(pdf, out):
    page = pdf[21]
    if "PLI for risk" not in page.get_text() or len(page.get_images()) != 1:
        raise ValueError("Unexpected Extended Data Figure 7 page")
    embedded = pdf.extract_image(page.get_images()[0][0])
    with Image.open(io.BytesIO(embedded["image"])) as src:
        im = src.convert("RGB")
    if im.size != (2161,1060):
        raise ValueError("Unexpected figure raster")
    rows = []
    for kind,axis,centers in [("del",131,[389,809]),("dup",1232,[1490,1910])]:
        ticks = stroke_centers(im,axis,3)
        if len(ticks)!=5 or max(abs((ticks[-1]-p)/(ticks[-1]-ticks[0])-(1-i/4)) for i,p in enumerate(ticks))>0.002:
            raise ValueError("Unexpected printed pLI axis")
        for group,x in zip(("nonrisk","risk"),centers):
            strokes = stroke_centers(im,x,146)
            if len(strokes) not in (2,3):
                raise ValueError("Unexpected horizontal hinges")
            q3 = (ticks[-1]-strokes[0])/(ticks[-1]-ticks[0])
            rows.append((kind,group,q3,strokes[0],ticks[0],ticks[-1]))
    save(out/"p114-figure-hinges.tsv",["cnv","group","upper_from_image","upper_px","one_px","zero_px"],rows)
    return {"page":22,"embedded_pixels":im.size,"printed_two_sided_P":{"del":0.0025,"dup":1.1e-5},
            "measure":"Upper horizontal box stroke calibrated against the five ticks in its own facet."}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    for n,h in SOURCE.items():
        with (args.inputs/n).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=h:
                raise ValueError("Article PDF checksum mismatch: "+n)
    args.out.mkdir()
    with pymupdf.open(args.inputs/"p073.pdf") as p073, pymupdf.open(args.inputs/"p114.pdf") as p114:
        result = {"source_sha256":SOURCE,"p073":read_splicing(p073,args.out),"p114":read_cnv(p114,args.out)}
    (args.out/"figure-readback.json").write_text(json.dumps(result,indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
