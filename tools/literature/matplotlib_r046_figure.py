"""Calibrate two Pan-GI atlas panels using the original PNGs and independently counted samples."""
import argparse
import base64
import csv
import hashlib
import io
import itertools
import json
from pathlib import Path

import numpy as np
from PIL import Image

PANELS = {"02a": ("level_1_annot_all", 125, 8, 7), "02b": ("level_1_annot_postnatal", 25, 9, 6)}


def blue_centers(rgb):
    pixels = set(zip(*np.where(np.all(rgb == (31, 119, 180), axis=2))))
    centers = []
    neighbors = set(itertools.product((-1, 0, 1), repeat=2)) - {(0, 0)}
    while pixels:
        component = [pixels.pop()]
        for y, x in component:
            for dy, dx in neighbors:
                point = (y + dy, x + dx)
                if point in pixels:
                    pixels.remove(point)
                    component.append(point)
        if len(component) >= 12:
            y, x = np.mean(component, axis=0)
            centers.append((float(x), float(y)))
    if len(centers) != 7:
        raise ValueError(f"Expected seven separate marker cores, found {len(centers)}")
    return sorted(centers)


def calibrate(ticks, values):
    if len(ticks) != len(values):
        raise ValueError("Visible ticks differ from the saved figure")
    slope, intercept = np.polyfit(ticks, values, 1)
    residual = max(abs(values - (slope * ticks + intercept)))
    return slope, intercept, float(abs(slope) * 1.5 + residual)


def measure(notebook, counts, key):
    group, x_first, nx, ny = PANELS[key]
    cells = json.loads(notebook.read_bytes())["cells"]
    cell = next(c for c in cells if 'FIGURES["_mean_var_expl_per_cov_ct_vs_nsample"]' in "".join(c["source"]))
    raw = base64.b64decode(next(o["data"]["image/png"] for o in cell["outputs"] if "image/png" in o.get("data", {})))
    rgb = np.asarray(Image.open(io.BytesIO(raw)).convert("RGB"))
    dark = np.max(rgb, axis=2) < 150
    left, bottom = int(dark.sum(axis=0).argmax()), int(dark.sum(axis=1).argmax())
    top = min(y for y in range(bottom) if dark[y:bottom + 1, left].all())
    xticks = np.flatnonzero(dark[bottom + 2, left + 1:]) + left + 1
    yticks = np.append(np.flatnonzero(dark[top:bottom, left - 2]) + top, bottom)
    sx, ox, xb = calibrate(xticks, x_first + 25 * np.arange(nx))
    sy, oy, yb = calibrate(yticks[::-1], 0.05 * np.arange(ny))
    rows = []
    for x, y in blue_centers(rgb):
        x_est, y_est = sx*x + ox, sy*y + oy
        names = [name for name, n in counts["samples"][group].items() if abs(x_est - n) <= xb]
        # These two types share a sample count. Their printed labels distinguish the heights.
        if key == "02b" and set(names) == {"Mesenchymal", "B and B plasma"}:
            names = ["Mesenchymal" if y_est > 0.2 else "B and B plasma"]
        if len(names) != 1:
            raise ValueError(f"Ambiguous marker at ({x}, {y}) for {key}: {names}")
        name = names[0]
        rows.append(dict(cell_type=name, samples=counts["samples"][group][name],
                         variance_from_figure=float(y_est), pixel_x=x, pixel_y=y,
                         samples_from_figure=float(x_est)))
    if len({r["cell_type"] for r in rows}) != 7:
        raise ValueError("A cell type mapped to multiple markers")
    return rows, dict(file=notebook.name, notebook_sha256=hashlib.sha256(notebook.read_bytes()).hexdigest(),
                      png_sha256=hashlib.sha256(raw).hexdigest(), execution_count=cell["execution_count"],
                      x_ticks_pixels=xticks.tolist(), y_ticks_pixels=yticks.tolist(),
                      x_calibration_bound_samples=xb, y_calibration_bound_fraction=yb,
                      upper_axis_from_ticks=float(sy*top + oy), rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--notebooks", required=True, type=Path)
    parser.add_argument("--sample-counts", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    counts = json.loads(args.sample_counts.read_bytes())
    args.out.mkdir()
    reports = {}
    for key in PANELS:
        paths = list(args.notebooks.glob(key + "_Variance*.ipynb"))
        if len(paths) != 1:
            raise ValueError(f"Provide the pinned {key} notebook")
        rows, reports[key] = measure(paths[0], counts, key)
        with (args.out / (key + ".tsv")).open("x", encoding="utf8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    (args.out / "calibration.json").write_text(json.dumps(reports, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
