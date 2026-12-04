"""Read the two published Figure 7c heatmap columns and the figure's own labeled color bar."""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from statistics import median

import fitz


def image_bytes(doc, xref):
    image = fitz.Pixmap(doc, xref)
    if image.n != 3 or image.alpha:
        raise ValueError("Unexpected published image colorspace")
    return image.width, image.height, image.samples


def patch(image, xs, ys):
    w, h, b = image
    pixels = [b[3*(w*y+x):3*(w*y+x)+3] for x in xs for y in ys if 0 <= x < w and 0 <= y < h]
    return tuple(median(p[channel] for p in pixels) for channel in range(3))


def extract(path):
    with fitz.open(path) as doc:
        page = doc[12]
        figures = {}
        for entry in page.get_images():
            xref = entry[0]
            xy = page.get_image_rects(xref)
            if len(xy) == 1 and 235 < xy[0].x0 < 242 and (entry[2], entry[3]) == (107, 456):
                figures["heatmap"] = (xref, xy[0])
            if len(xy) == 1 and 270 < xy[0].x0 < 276 and (entry[2], entry[3]) == (92, 19):
                figures["legend"] = (xref, xy[0])
        heat = image_bytes(doc, figures["heatmap"][0])
        bar = image_bytes(doc, figures["legend"][0])
        box = figures["legend"][1]
        ticks = set()
        for drawing in page.get_drawings():
            rec = drawing["rect"]
            if (drawing["type"] == "s" and 272 < rec.x0 < 295 and abs(rec.width) < 1e-4 and
                    0.7 < rec.height < 1 and 191.5 < rec.y0 < 192.2):
                ticks.add(round(rec.x0, 5))
        if len(ticks) != 3:
            raise ValueError("Cannot identify the three labeled legend ticks")
        low, zero, high = sorted(ticks)
        if abs((high-zero) - (zero-low)) > 1e-4:
            raise ValueError("Unexpected color-bar tick spacing")
        marked = []
        heat_box = figures["heatmap"][1]
        for drawing in page.get_drawings():
            rec = drawing["rect"]
            if (drawing["type"] == "s" and 263.90 < rec.x0 < 264.05 and 1.5 < rec.width < 1.7 and
                    rec.height < 0.02 and heat_box.y0 <= rec.y0 <= heat_box.y1):
                marked.append(1 + int(67 * (rec.y0 - heat_box.y0) / heat_box.height))
        if sorted(marked) != [1, 2, 3, *range(59, 68)]:
            raise ValueError("Cannot verify the twelve row markers next to the published labels")
        pixels = range(1, bar[0]-1)
        palette = [(0.2 * (box.x0 + (x+0.5)*box.width/bar[0] - zero)/(high-zero),
                    patch(bar, [x], range(4, bar[1]-4))) for x in pixels]
        steps = [b[0]-a[0] for a,b in zip(palette, palette[1:])]
        def scored(color):
            return min(palette, key=lambda v: math.dist(v[1], color))[0]
        tiles = []
        for row in range(67):
            y = int((row+0.5)*heat[1]/67)
            vals = {}
            for sig, xs in (("SAMac1", range(10,44)), ("SAMac2", range(64,98))):
                color = patch(heat, xs, range(y-1, y+2))
                subs = [scored(patch(heat, range(start,start+5), [yy])) for start in range(xs.start,xs.stop-4,6)
                        for yy in range(y-1,y+2)]
                vals[sig] = {"rgb_median": color, "approximate_score": scored(color),
                             "within_tile_patch_score_range": [min(subs), max(subs)]}
            tiles.append({"printed_row_top_to_bottom": row+1, **vals})
        return {"source_pdf_sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "page_1based":13,
                "pyMuPDF": fitz.VersionBind, "heatmap_xref": figures["heatmap"][0], "legend_xref": figures["legend"][0],
                "heatmap_size": heat[:2], "legend_size": bar[:2], "heatmap_rgb_sha256": hashlib.sha256(heat[2]).hexdigest(),
                "legend_rgb_sha256": hashlib.sha256(bar[2]).hexdigest(), "tick_pdf_x_points_for_minus_0_2_zero_plus_0_2": sorted(ticks),
                "printed_condition_groups": {"Glucocorticoid": [1], "PA": [2, 3], "TPP (different durations)": list(range(59, 68))},
                "score_units_per_legend_pixel": median(steps),
                "tile_sampling": "Within-row median RGB of 34 by 3 central pixels per column; nearest median RGB in the printed legend, calibrated to its vector tick positions. Source is compressed raster. Sub-patches indicate sampling variation.",
                "condition_assignment": "Rows preserve the published vertical order. The authors' external activationConditions_PR.csv is absent from their code archive. The PDF labels selected examples only. Unlabeled rows have no assigned condition.",
                "tiles": tiles}


def distribution(scores, panel):
    with scores.open(newline="") as f:
        observed = list(csv.DictReader(f, delimiter="\t"))
    names = ["SAMac1vSAMac2_top100","SAMac2vSAMac1_top100"]
    if len(observed) != 67 or not all(n in observed[0] for n in names):
        raise ValueError("Expected both signed gene sets in all 67 named conditions")
    ref = [[r[n]["approximate_score"] for n in ("SAMac1","SAMac2")] for r in panel["tiles"]]
    obs = [[float(r[n]) for n in names] for r in observed]
    def near(points, other):
        values = sorted(min(math.dist(a,b) for b in other) for a in points)
        return {"median": median(values), "maximum": max(values)}
    # The pointers identify one condition, a pair and a duration series. The order of conditions
    # within a bracket is unspecified, so compare the corresponding means.
    patterns = {"Glucocorticoid": r"_GC_[0-9]+h$", "PA": r"_PA_[0-9]+h$",
                "TPP (different durations)": r"_TPP_[0-9]+(?:min|h)$"}
    labeled = {}
    for key, positions in panel["printed_condition_groups"].items():
        indices = [i for i,r in enumerate(observed) if re.search(patterns[key], r["sample_id"])]
        if len(indices) != len(positions):
            raise ValueError(f"The printed bracket size differs from the deposited condition labels: {key}")
        matched = [obs[i] for i in indices]
        printed = [ref[j-1] for j in positions]
        labeled[key] = {"conditions": len(positions), "published_row_numbers": positions,
                        "original_expression_mean": [sum(r[i] for r in matched)/len(matched) for i in range(2)],
                        "approximate_figure_mean": [sum(r[i] for r in printed)/len(printed) for i in range(2)]}
    return {"units":"GSVA score", "qualifier":"Unordered figure comparison. Paired coordinates retain both signatures within a row. Nearest distances describe the two point clouds and do not infer row identities.",
            "independently_labeled_brackets": labeled, "bracket_signature_order": names,
            "printed_pixel_spacing":panel["score_units_per_legend_pixel"], "printed_to_expression_nearest_2D":near(ref,obs),
            "expression_to_printed_nearest_2D":near(obs,ref), "marginal_sorted_maximum_absolute_distance":{
                n:max(abs(a-b) for a,b in zip(sorted(r[i] for r in ref), sorted(r[i] for r in obs)))
                for i,n in enumerate(names)}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", type=Path, required=True)
    p.add_argument("--scores", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    data = extract(a.pdf)
    if a.scores:
        data["distribution_comparison"] = distribution(a.scores, data)
    a.out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
