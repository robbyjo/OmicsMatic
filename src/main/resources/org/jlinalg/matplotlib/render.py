# SPDX-License-Identifier: GPL-3.0-or-later
"""Render one typed figure with the installed original Matplotlib package."""
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import sys
import warnings
from collections import defaultdict
from pathlib import Path

FIELDS = ("row", "series", "x_label", "y_label", "x", "y", "lower", "upper", "end", "base", "artist", "color")


def records(path, required):
    opening = gzip.open if path.lower().endswith(".gz") else open
    with opening(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if not header or any(not field.strip() for field in header) or len(header) != len(set(header)):
            raise ValueError("Supply a nonempty TSV header with unique named fields.")
        for name in required:
            if name not in header:
                raise ValueError("Required TSV column is absent: " + name)
        for n, values in enumerate(reader, 1):
            if len(values) != len(header):
                raise ValueError("TSV row %d has the wrong number of fields." % n)
            yield n, dict(zip(header, values))


def number(value, name, row):
    try:
        v = float(value)
    except (ValueError, OverflowError):
        v = float("nan")
    if not math.isfinite(v):
        raise ValueError("Supply finite numeric values for %s at input row %d." % (name, row))
    return v


def prepare(req):
    columns = {key: req[key] for key in ("x", "y", "series", "end", "lower", "upper", "value",
                                           "label", "label-x", "label-y") if key in req}
    groups = {}
    cat = {"x": {}, "y": {}}
    sizes = 0
    for row_number, src in records(req["input"], columns.values()):
        series = src[columns["series"]] if "series" in columns else ""
        if "series" in columns and not series.strip():
            raise ValueError("Supply a series label at input row %d." % row_number)
        item = dict.fromkeys(FIELDS, "")
        item.update(row=row_number, series=series)
        for axis in ("x", "y"):
            raw = src[columns[axis]]
            if req[axis + "-type"] == "numeric":
                value = number(raw, columns[axis], row_number)
            else:
                if not raw.strip():
                    raise ValueError("Supply a category for %s at input row %d." % (columns[axis], row_number))
                value = cat[axis].setdefault(raw, len(cat[axis]))
                item[axis + "_label"] = raw
            item[axis] = value
        for field in ("end", "lower", "upper", "value"):
            if field in columns:
                item[field] = number(src[columns[field]], columns[field], row_number)
        if req["kind"] == "interval" and item["end"] < item["x"]:
            raise ValueError("Interval end precedes its start at input row %d." % row_number)
        if req["kind"] == "errorbar" and not item["lower"] <= item[req["error-axis"]] <= item["upper"]:
            raise ValueError("Error bounds must enclose the estimate at input row %d." % row_number)
        if "label" in columns:
            label = src[columns["label"]]
            item.update(label=label if label.strip() else "", label_x="", label_y="")
            if item["label"]:
                for axis in ("x", "y"):
                    key = "label-" + axis
                    item["label_" + axis] = (number(src[columns[key]], columns[key], row_number)
                                              if key in columns else item[axis])
        groups.setdefault(series, []).append(item)
        sizes += 1
    if not sizes:
        raise ValueError("Supply at least one data row.")
    return groups, cat, sizes


def palette(req, groups, mpl, plt):
    if "colors" not in req:
        palette_colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
        return {s: palette_colors[i % len(palette_colors)] for i, s in enumerate(groups)}
    colors = {}
    for n, row in records(req["colors"], ("series", "color")):
        s, c = row["series"], row["color"]
        if s in colors or not mpl.colors.is_color_like(c):
            raise ValueError("Supply a unique series and valid matplotlib color at palette row %d." % n)
        colors[s] = c
    if colors.keys() != groups.keys():
        raise ValueError("The color table must contain every observed series exactly once, with no extra series.")
    return colors


def heatmap(req, rows, categories, fig, ax, mpl, np):
    height, width = len(categories["y"]), len(categories["x"])
    present = {(r["y"], r["x"]) for r in rows}
    if len(present) != len(rows):
        raise ValueError("The heatmap has duplicate x/y pairs. Supply one value per cell.")
    if len(present) != height * width:
        raise ValueError("The heatmap is incomplete. Supply one finite value for each x/y pair.")
    matrix = np.empty((height, width), dtype=float)
    for r in rows:
        matrix[r["y"], r["x"]] = r["value"]
    mesh = ax.pcolormesh(np.arange(width + 1), np.arange(height + 1), matrix, shading="flat",
                         cmap=req["cmap"], vmin=req.get("vmin"), vmax=req.get("vmax"))
    if req["square"]:
        ax.set_aspect("equal")
    ax.invert_yaxis()
    if req["colorbar"]:
        fig.colorbar(mesh, ax=ax)
    fig.canvas.draw()
    values = np.asarray(mesh.get_array()).reshape(height, width)
    colors = mesh.get_facecolors().reshape(height, width, 4)
    # Matplotlib 3.3 exposes QuadMesh polygons through its public paths API.
    if hasattr(mesh, "get_coordinates"):
        coordinates = mesh.get_coordinates()
        corners = None
    else:
        coordinates = None
        corners = mesh.get_paths()
    for r in rows:
        y, x = r["y"], r["x"]
        if coordinates is not None:
            center = (coordinates[y, x] + coordinates[y + 1, x + 1]) / 2
        else:
            vertices = corners[y * width + x].vertices
            center = (vertices[0] + vertices[2]) / 2
        r.update(x=float(center[0]), y=float(center[1]), value=float(values[y, x]),
                 artist=type(mesh).__name__, color=mpl.colors.to_hex(colors[y, x], keep_alpha=True))
    low, high = mesh.get_clim()
    return dict(cmap=mesh.get_cmap().name, vmin=float(low), vmax=float(high),
                square=req["square"], colorbar=req["colorbar"])


def render(req, out, mpl, plt, np):
    groups, categories, n = prepare(req)
    colors = palette(req, groups, mpl, plt)
    fig, ax = plt.subplots(figsize=(req["width"], req["height"]), dpi=req["dpi"])
    try:
        details = {}
        fields = FIELDS
        # Bind global category order before drawing each series.
        for axis, mapping in categories.items():
            if mapping:
                offset = 0.5 if req["kind"] == "heatmap" else 0
                getattr(ax, "set_" + axis + "ticks")([i + offset for i in mapping.values()])
                getattr(ax, "set_" + axis + "ticklabels")(list(mapping))
        handles, values = [], []
        bottoms = defaultdict(float)
        for index, (series, rows) in enumerate(groups.items()):
            if req["kind"] == "heatmap":
                details["heatmap"] = heatmap(req, rows, categories, fig, ax, mpl, np)
                fields = FIELDS + ("value",)
                values.extend(rows)
                continue
            x = np.asarray([r["x"] for r in rows], dtype=float)
            y = np.asarray([r["y"] for r in rows], dtype=float)
            color, kind = colors[series], req["kind"]
            if kind == "scatter":
                art = ax.scatter(x, y, color=color)
                points = art.get_offsets()
                shade = art.get_facecolors()[0]
                if "label" in req:
                    fields = FIELDS + ("label", "label_x", "label_y")
                    for r in rows:
                        if r["label"]:
                            text_artist = ax.text(r["label_x"], r["label_y"], r["label"])
                            r["label"] = text_artist.get_text()
                            r["label_x"], r["label_y"] = map(float, text_artist.get_position())
            elif kind == "line":
                art, = ax.plot(x, y, color=color)
                points = art.get_xydata()
                shade = art.get_color()
            elif kind == "interval":
                art = ax.hlines(y, x, [r["end"] for r in rows], color=color)
                segments = art.get_segments()
                points = [seg[0] for seg in segments]
                for r, seg in zip(rows, segments):
                    r["end"] = float(seg[1, 0])
                shade = art.get_colors()[0]
            elif kind == "errorbar":
                h = req["error-axis"] == "x"
                target = x if h else y
                lo = target - np.asarray([r["lower"] for r in rows])
                hi = np.asarray([r["upper"] for r in rows]) - target
                err = np.vstack((lo, hi))
                if not np.isfinite(err).all():
                    raise ValueError("Error magnitudes exceed the supported finite numeric range.")
                art = ax.errorbar(x, y, xerr=err if h else None, yerr=None if h else err,
                                  fmt="o", linestyle="none", color=color)
                point_artist, _, bars = art.lines
                points = point_artist.get_xydata()
                for r, seg in zip(rows, bars[0].get_segments()):
                    r["lower"], r["upper"] = map(float, seg[:, 0 if h else 1])
                shade = point_artist.get_color()
            else:
                horizontal = req["orientation"] == "horizontal"
                axis, heights = (y, x) if horizontal else (x, y)
                if len(set(axis)) != len(axis):
                    raise ValueError("A bar series contains duplicate positions; supply one preaggregated value per series and position.")
                if req["bar-mode"] == "stacked":
                    width = 0.8
                    positions = axis
                    bases = []
                    for v, yval in zip(axis, heights):
                        key = (v, yval < 0)
                        bases.append(bottoms[key])
                        bottoms[key] += yval
                else:
                    width = 0.8 / len(groups)
                    positions = axis + (index - (len(groups) - 1) / 2) * width
                    bases = np.zeros_like(heights)
                if horizontal:
                    art = ax.barh(positions, heights, height=width, left=bases, color=color)
                else:
                    art = ax.bar(positions, heights, width=width, bottom=bases, color=color)
                points = []
                for r, bar in zip(rows, art.patches):
                    bx, by = bar.get_xy()
                    bw, bh = bar.get_width(), bar.get_height()
                    pts = (bx + bw, by + bh / 2) if horizontal else (bx + bw / 2, by + bh)
                    points.append(pts)
                    r["base"] = float(bx if horizontal else by)
                shade = art.patches[0].get_facecolor()
            if len(points) != len(rows):
                raise ValueError("Original artist count differs from input row count.")
            handles.append(art)
            for r, xy in zip(rows, points):
                r["x"], r["y"] = map(float, xy)
                r["artist"] = type(art).__name__
                r["color"] = mpl.colors.to_hex(shade, keep_alpha=True)
                values.append(r)
        ax.set(xlabel=req.get("xlabel", req["x"]), ylabel=req.get("ylabel", req["y"]),
               title=req.get("title", ""))
        for axis in ("x", "y"):
            if axis + "min" in req:
                getattr(ax, "set_" + axis + "lim")(req[axis + "min"], req[axis + "max"])
        if req["invert-x"]:
            ax.invert_xaxis()
        if req["invert-y"]:
            ax.invert_yaxis()
        if req["legend"] and "series" in req:
            # Pass explicit labels after construction so leading underscores remain literal.
            legend = ax.legend(handles, [str(i + 1) for i in range(len(groups))])
            for label, series in zip(legend.get_texts(), groups):
                label.set_text(series)
        form = req["format"]
        graphic = out / ("plot." + form)
        metadata = {"Date": None} if form == "svg" else {"CreationDate": None} if form == "pdf" else {}
        fig.savefig(graphic, format=form, dpi=req["dpi"], metadata=metadata)
        with (out / "artists.tsv").open("w", newline="", encoding="utf-8") as f:
            table = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
            table.writeheader()
            table.writerows(sorted(values, key=lambda r: r["row"]))
        details.update(rows=n, series=list(groups), categories={k: list(v) for k, v in categories.items()},
                       xlim=list(map(float, ax.get_xlim())), ylim=list(map(float, ax.get_ylim())),
                       artists_sha256=hashlib.sha256((out / "artists.tsv").read_bytes()).hexdigest(),
                       plot_sha256=hashlib.sha256(graphic.read_bytes()).hexdigest())
        return details
    finally:
        plt.close(fig)


def main():
    req = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out = Path(sys.argv[2])
    os.environ["MPLCONFIGDIR"] = str(Path.cwd() / "mplconfig")
    try:
        import matplotlib as mpl
        mpl.use("Agg", force=True)
        import numpy as np
        from matplotlib import pyplot as plt
    except (ImportError, OSError) as exc:
        print("Install a compatible matplotlib and NumPy in the selected --python environment: " + str(exc), file=sys.stderr)
        return 3
    version = str(mpl.__version__)
    if req.get("expected-version", version) != version:
        print("Requested matplotlib %s; selected Python provides %s. Select a matching --python environment."
              % (req["expected-version"], version), file=sys.stderr)
        return 3
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mpl.rcdefaults()
        mpl.rcParams["svg.fonttype"] = req["svg-fonttype"]
        mpl.rcParams["svg.hashsalt"] = "OmicsMatic"
        if "text.parse_math" in mpl.rcParams:
            mpl.rcParams["text.parse_math"] = False
        info = render(req, out, mpl, plt, np)
    info.update(matplotlib_version=version, numpy_version=np.__version__, python_version=platform.python_version(),
                backend=mpl.get_backend(), kind=req["kind"], format=req["format"],
                warnings=list(dict.fromkeys(str(w.message) for w in caught)))
    (out / "runtime.json").write_text(json.dumps(info, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        status = main()
    except (ValueError, TypeError, OSError, csv.Error) as exc:
        print("Check the named columns, values and figure settings. " + str(exc), file=sys.stderr)
        status = 2
    sys.exit(status)

