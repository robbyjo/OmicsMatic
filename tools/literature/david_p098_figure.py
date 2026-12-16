"""Read the ten original Figure 2j vector bars, calibrated with separate axis ticks."""
import argparse
import csv
from collections import Counter
import hashlib
import json
import math
import statistics
import unicodedata
from pathlib import Path

import pymupdf


def measure(pdf_path, scores_path):
    if hashlib.sha256(pdf_path.read_bytes()).hexdigest() != "d6a8648f5cea0de38a8c5c1b994187bc6b7966aa97498106ccaaff8ebf0ce96d":
        raise ValueError("Expected publisher PDF, DOI 10.1038/s41588-026-02745-1")
    with pymupdf.open(pdf_path) as pdf:
        page = pdf[3]
        drawings = page.get_drawings()
        lines = [line for block in page.get_text("dict")["blocks"] if "lines" in block
                 for line in block["lines"]]
    bars = sorted([d["rect"] for d in drawings if d["type"] == "f" and len(d["items"]) == 1
                   and d["items"][0][0] == "re" and 420 < d["rect"].y0 < 506
                   and 183.15 < d["rect"].x0 < 183.16 and math.isclose(d["rect"].height, 8.358, abs_tol=0.001)
                   and d["fill"][2] == 1.0], key=lambda r: r.y0)
    assert len(bars) == 10
    ticks = sorted([d["rect"].x0 for d in drawings if d["type"] == "s" and
                    math.isclose(d["rect"].height, .874, abs_tol=.001)
                    and d["rect"].width == 0 and 205 < d["rect"].x0 < 234
                    and 514.5 < d["rect"].y0 < 514.55])
    assert len(ticks) == 2
    unit = (ticks[1] - ticks[0]) / 10
    zero = ticks[0] - 10 * unit
    axislabels = [w for line in lines if 514 < line["bbox"][1] < 517
                  for w in line["spans"] if 181 < w["bbox"][0] < 235]
    assert [w["text"] for w in sorted(axislabels, key=lambda w: w["bbox"][0])] == ["0", "10", "20"]
    with scores_path.open(encoding="utf-8") as f:
        scores = list(csv.DictReader(f, delimiter="\t"))[:10]
    points = []
    for rank, (bar, row) in enumerate(zip(bars, scores), 1):
        matching = [line for line in lines if 184 < line["bbox"][0] < 188
                    and bar.y0 < (line["bbox"][1] + line["bbox"][3]) / 2 < bar.y1]
        assert len(matching) == 1 and rank == int(row["cluster"])
        label = unicodedata.normalize("NFKC", "".join(s["text"] for s in matching[0]["spans"]))
        value = (bar.x1 - zero) / unit
        score = float(row["score"])
        points.append(dict(rank=rank, label=label, source_score=score, vector_score=value,
                           absolute_difference=abs(value - score)))
    # Each color is tied to the labeled group directly above it in panel 2k.
    palette_rank = {(0.894, 0.102, 0.110): 1, (0.216, 0.494, 0.722): 2,
                    (0.302, 0.686, 0.290): 3, (0.596, 0.306, 0.639): 4,
                    (1.000, 0.498, 0.000): 5, (1.000, 1.000, 0.200): 6,
                    (0.651, 0.337, 0.157): 7, (0.969, 0.506, 0.749): 8,
                    (0.702, 0.804, 0.890): 9, (0.651, 0.847, 0.329): 10}
    group_counts = Counter()
    size_legend = []
    edge_legend = []
    gray_edges = []
    for drawing in drawings:
        box = drawing["rect"]
        if not (267 < box.x0 and box.x1 < 541 and 410 < box.y0 and box.y1 < 540):
            continue
        components = [item[0] for item in drawing["items"]]
        if drawing["type"] == "f" and components == ["c"] * 4:
            color = tuple(round(c, 3) for c in drawing["fill"])
            if color in palette_rank:
                group_counts[palette_rank[color]] += 1
            elif color == (0.648,) * 3 and 395 < box.x0 < 436 and 512 < box.y0 < 521:
                size_legend.append(drawing["seqno"])
        if drawing["type"] == "s" and components == ["l"] and all(abs(c - 0.6) < .01 for c in drawing["color"]):
            if 463 < box.x0 < 466 and 481 < box.x1 < 486 and 515 < box.y0 < 526 and box.height < .2:
                edge_legend.append(drawing["seqno"])
            else:
                gray_edges.append(drawing["seqno"])
    assert len(size_legend) == 3 and len(edge_legend) == 2 and len(group_counts) == 10
    network = {"figure": "2k", "colored_node_circles": sum(group_counts.values()),
               "colored_nodes_by_rank": dict(sorted(group_counts.items())),
               "single_gray_edge_strokes": len(gray_edges), "gray_node_size_legend_excluded": len(size_legend),
               "gray_edge_width_legend_excluded": len(edge_legend),
               "go_ids_for_individual_circles_published": False}
    return {"figure_2k_vector_counts": network, "pdf_page_one_based": 4, "figure": "2j", "pymupdf": pymupdf.VersionBind,
            "ticks_pdf_points": dict(zip(["10", "20"], ticks)), "calibrated_zero": zero,
            "points_per_score": unit, "mean_absolute_difference": statistics.mean(
                p["absolute_difference"] for p in points),
            "max_absolute_difference": max(p["absolute_difference"] for p in points), "bars": points}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper_pdf", type=Path)
    parser.add_argument("clusters", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("x", encoding="utf-8") as target:
        json.dump(measure(args.paper_pdf, args.clusters), target, indent=2, ensure_ascii=False)
        target.write("\n")
