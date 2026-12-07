"""Recover the human immune-cell panels of the original P148 Figure 7 PDF."""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import fitz
import numpy as np
import openpyxl


def rectangles(path):
    """Preserve the area of the two four-sided polygons with a tilted edge."""
    lines = []
    for item in path["items"]:
        if item[0] == "re":
            rect = item[1]
            yield rect.x0, rect.height
        elif item[0] == "l":
            lines.append(item)
        else:
            raise ValueError(f"Unexpected bar primitive {item[0]}")
    if lines:
        assert len(lines) == 4 and lines[-1][2] == lines[0][1]
        x, y = np.array([[p[1].x, p[1].y] for p in lines]).T
        x, left = x - min(x), min(x)
        y = y - min(y)
        area = abs(x @ np.roll(y, 1) - y @ np.roll(x, 1)) / 2
        yield float(left), float(area / max(x))


def source_labels(page, paths):
    words = defaultdict(list)
    for x0, y0, _, _, word, *_ in page.get_text("words"):
        if 286.5 < x0 < 347 and 62 < y0 < 166:
            words[round(y0, 1)].append((x0, word))
    labels = [" ".join(w for _, w in sorted(line)) for _, line in sorted(words.items())]
    assert len(labels) == 22
    return dict(zip((p["fill"] for p in paths[57:79]), labels))


def stacks(paths, labels, start, points_per_unit):
    bars = [list(rectangles(p)) for p in paths[start:start + 22]]
    positions = sorted({x for series in bars for x, _ in series})
    centers = []
    for x in positions:
        if not centers or x - centers[-1] > 0.1:
            centers.append(x)
    gaps = np.diff(centers)
    boundaries = np.flatnonzero(gaps > 1.5 * np.median(gaps)) + 1
    groups = np.repeat(np.arange(1, 5), np.diff([0, *boundaries, len(centers)]))
    data = np.zeros((len(centers), 22))
    for j, series in enumerate(bars):
        seen = set()
        for x, height in series:
            i = int(np.argmin(abs(np.array(centers) - x)))
            assert abs(centers[i] - x) < 0.1 and i not in seen
            seen.add(i)
            data[i, j] = height / points_per_unit
    return data, [labels[p["fill"]] for p in paths[start:start + 22]], groups


def series_tsv(path, labels, values):
    with path.open("w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["Mixture", *labels])
        for i, row in enumerate(values, 1):
            w.writerow([f"figure-column-{i:03d}", *map(repr, map(float, row))])


def box_points(paths, out):
    described = {}
    for label, xmin, xmax, zero, step_y, step_value in (
            ("Plasma cells", 370, 412, 137.70, 17.537, .1),
            ("Mast cells resting", 435, 476, 137.70, 19.133, .05),
            ("NK cells resting", 498, 539, 137.70, 20.916, .05)):
        groups = defaultdict(list)
        for p in paths:
            r = p["rect"]
            if (p["type"] != "f" or len(p["items"]) != 4
                    or any(i[0] != "c" for i in p["items"])
                    or not (xmin < r.x0 < xmax and 60 < r.y0 < 139 and .8 < r.width < 1)):
                continue
            rx, ry = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
            groups[tuple(p["fill"])].append((rx, (zero - ry) * step_value / step_y))
        ordered = sorted(groups.values(), key=lambda v: np.median([p[0] for p in v]))
        assert len(ordered) == 4
        directory = out / label.replace(" ", "-")
        directory.mkdir()
        with (directory/"relative.tsv").open("w") as fractions, (directory/"groups.tsv").open("w") as labels:
            fractions.write("Mixture\t" + label + "\n")
            labels.write("mixture\tgroup\n")
            for i, pts in enumerate(ordered, 1):
                for j, (_, value) in enumerate(pts, 1):
                    key = f"marker-{i}-{j:03d}"
                    # Centers at zero vary slightly with PDF coordinate precision.
                    fractions.write(f"{key}\t{max(0., round(value, 5))}\n")
                    labels.write(f"{key}\tSubtype {i}\n")
        described[label] = {str(i): dict(filled_markers=len(pts), median=float(np.median(
            [p[1] for p in pts]))) for i, pts in enumerate(ordered, 1)}
    return described


def model_table(path):
    sheet = openpyxl.load_workbook(path, data_only=True, read_only=True)["Supplementary_Table_23"]
    subtype, mode = None, None
    records = []
    for row in sheet.values:
        label, field, _, p = row[:4]
        if str(label).startswith("Multivariate analysis for Subtype"):
            subtype = str(label).rsplit(" ", 1)[-1]
        elif label in ("LM22 abs", "LM22 ratio"):
            mode = label
        elif field == "Subtype":
            records.append((subtype, mode, str(label), p))
    return dict(named_coefficients=sum(isinstance(r[3], (int, float)) for r in records),
                explicit_no_feature_rows=sum(r[2].lower() == "none" for r in records),
                group_blocks=len(set(r[0] for r in records)), model_p_values_are_mixture_qc=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("paper_pdf", type=Path)
    ap.add_argument("supplement_xlsx", type=Path)
    ap.add_argument("private_output", type=Path)
    args = ap.parse_args()
    out = args.private_output
    out.mkdir(parents=True, exist_ok=False)
    document = fitz.open(args.paper_pdf)
    page = document[10]
    paths = page.get_drawings()
    labels = source_labels(page, paths)
    absolute_scale = (paths[52]["rect"].y0 - paths[48]["rect"].y0) / 4
    relative_scale = paths[56]["rect"].y0 - paths[54]["rect"].y0
    absolute, names, groups = stacks(paths, labels, 2, absolute_scale)
    relative, names2, groups2 = stacks(paths, labels, 24, relative_scale)
    assert names == names2 and len(names) == len(set(names)) == 22
    assert np.array_equal(groups, groups2) and absolute.shape == relative.shape == (121, 22)
    series_tsv(out / "absolute.tsv", names, absolute)
    series_tsv(out / "relative.tsv", names, relative)
    (out / "groups.tsv").write_text("mixture\tgroup\n" + "".join(
        f"figure-column-{i:03d}\tSubtype {g}\n" for i, g in enumerate(groups, 1)))
    normalized = absolute / absolute.sum(axis=1)[:, None]
    discrepancy = np.abs(relative - normalized)
    bars = box_points(paths, out)
    for label, summaries in bars.items():
        for group, metrics in summaries.items():
            v = relative[groups == int(group), names.index(label)]
            metrics.update(stacked_columns=len(v), stacked_median=float(np.median(v)))
    results = dict(source_sha256=hashlib.sha256(args.paper_pdf.read_bytes()).hexdigest(),
                   sampled_stacks_per_mode=len(groups), immune_classes=len(names),
                   absolute_and_relative_cells=2 * int(absolute.size),
                   group_counts=dict(Counter(map(str, groups))), relative_axis_points=relative_scale,
                   absolute_axis_points_per_unit=absolute_scale,
                   maximum_absolute_difference_normalized_vs_relative=float(discrepancy.max()),
                   median_absolute_difference_normalized_vs_relative=float(np.median(discrepancy)),
                   count_absolute_difference_gt_0_005=int((discrepancy > .005).sum()),
                   min_relative_column_sum=float(relative.sum(axis=1).min()),
                   max_relative_column_sum=float(relative.sum(axis=1).max()),
                   boxplot_filled_markers=bars,
                   supplementary_table_23=model_table(args.supplement_xlsx))
    (out / "aggregate.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
