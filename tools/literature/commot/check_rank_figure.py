"""Recover Figure 7b bar heights from the published P094 PDF using its vector artwork."""

import argparse
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen

from pypdf import PdfReader


PDF_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/PMC13649600.1.pdf"
PDF_SHA256 = "dbd03d2e22051097ca4765b1a39a71a6df86e6cd5bc74139faa647b1abe38a30"
ROLES = Path(__file__).resolve().parents[3] / "docs/literature/commot/SOURCE-ROLES.json"


def tick_heights(operations, axis_x, count):
    """Read horizontal tick strokes at a common x coordinate in PDF points."""
    ticks = []
    for i, (matrix, operator) in enumerate(operations[:-4]):
        if operator != b"cm" or [float(x) for x in matrix[:4]] != [1, 0, 0, 1]:
            continue
        x, y = map(float, matrix[4:])
        if abs(x - axis_x) > 0.001 or not 597 < y < 671:
            continue
        following = operations[i + 1:i + 5]
        if [op for _, op in following] != [b"m", b"l", b"S", b"Q"]:
            continue
        start, end = following[0][0], following[1][0]
        if list(start) == [0, 0] and end[1] == 0 and -3 < end[0] < 0:
            ticks.append(y)
    ticks.sort()
    if len(ticks) != count or any(not math.isclose(b - a, ticks[1] - ticks[0], abs_tol=0.001)
                                   for a, b in zip(ticks, ticks[1:])):
        raise ValueError("Unexpected axis tick positions")
    return ticks


def measure(operations, axis_x, tick_count, axis_max, labels, saved):
    ticks = tick_heights(operations, axis_x, tick_count)
    bars = []
    for i, (coords, operator) in enumerate(operations[:-1]):
        if operator != b"re" or operations[i + 1][1] != b"f":
            continue
        x, y, width, height = map(float, coords)
        if axis_x < x < axis_x + 110 and abs(y - ticks[0]) < 0.001 and 8.8 < width < 8.9:
            bars.append((x, height))
    bars.sort()
    if len(bars) != len(labels) or len(labels) != 10:
        raise ValueError("Expected ten labeled bars")
    if abs(ticks[0] - saved["zero_tick_y_pt"]) > 0.001 or abs(ticks[-1] - saved["highest_labeled_tick_y_pt"]) > 0.001:
        raise ValueError("Axis coordinates differ from the source record")
    rows = []
    for i, ((_, height), label) in enumerate(zip(bars, labels)):
        score = height * axis_max / (ticks[-1] - ticks[0])
        if abs(height - saved["bar_heights_pt"][i]) > 0.001 or abs(score - saved["approximate_scores"][i]) > 0.002:
            raise ValueError("Source-record mismatch for " + label)
        rows.append((label, height, score))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path, help="Use a local copy of the original PDF")
    args = parser.parse_args()
    if args.pdf:
        payload = args.pdf.read_bytes()
    else:
        with urlopen(PDF_URL, timeout=120) as stream:
            payload = stream.read()
    if hashlib.sha256(payload).hexdigest() != PDF_SHA256:
        raise ValueError("The PDF differs from the cited version")
    publication = json.loads(ROLES.read_text(encoding="utf-8"))["roles"]["commot"]["P094"]["published_figure_7"]
    evidence = publication["panel_7b_graphical_estimates"]
    if evidence["pdf_sha256"] != PDF_SHA256 or evidence["pdf_page_one_based"] != 12:
        raise ValueError("The source record refers to another figure")
    operations = PdfReader(io.BytesIO(payload)).pages[11].get_contents().operations
    # The labeled extremes on the published artwork are 0 to 20 and 0 to 120.
    axes = [("recipients", "recipient", 313.62381, 9, 20), ("pathways", "pathway", 443.144012, 7, 120)]
    print("series\trank\tpublished_label\tbar_height_pt\tgraphic_estimate")
    for series, key, x, count, highest in axes:
        labels = publication["panel_7b_top_" + key + "_labels_in_plot_order"]
        if highest != evidence[series]["highest_labeled_tick"]:
            raise ValueError("Unexpected tick calibration")
        rows = measure(operations, x, count, highest, labels, evidence[series])
        for rank, (label, height, score) in enumerate(rows, start=1):
            print(f"{series}\t{rank}\t{label}\t{height:.3f}\t{score:.3f}")


if __name__ == "__main__":
    main()
