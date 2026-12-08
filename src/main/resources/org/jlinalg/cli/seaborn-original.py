"""Run one source-versioned seaborn plot and export its actual Matplotlib artists."""
import csv
import gzip
import json
import os
import sys
import tempfile
import warnings


def notice(text):
    print("WARNING. " + str(text).replace("\n", " "), flush=True)


def table(name, header, rows):
    with open(name + ".tsv", "w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(format(v, ".17g") if isinstance(v, (float, np.floating)) else v for v in row)


def read_header(path):
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t"), [])
    if not header or any(not x for x in header) or len(set(header)) != len(header):
        raise ValueError("Supply a tab-separated table with unique nonempty column headers")
    return header


def numeric(frame, columns):
    for col in dict.fromkeys(columns):
        frame[col] = pd.to_numeric(frame[col].replace(["", "NA", "NaN", "nan", "N/A"], np.nan), errors="raise")


def cluster(o, frame, summary):
    first = o.get("row-label", frame.columns[0])
    cols = o["columns"].split(",") if "columns" in o else [c for c in frame.columns if c != first]
    if not cols or first in cols or len(set(cols)) != len(cols):
        raise ValueError("Select unique numeric --columns and a separate --row-label")
    if frame[first].duplicated().any() or frame[first].eq("").any():
        raise ValueError("Supply unique nonempty row labels in --row-label")
    numeric(frame, cols)
    data = frame.set_index(first)[cols]
    if not len(data) or not data.shape[1]:
        raise ValueError("The matrix has no data")
    rows, columns = list(range(len(data))), list(range(len(cols)))
    if o["kind"] == "clustermap":
        if not np.isfinite(data.to_numpy()).all():
            raise ValueError("Clustering requires finite matrix values. Supply a complete matrix")
        kw = dict(method=o.get("method", "average"), metric=o.get("metric", "euclidean"),
                  row_cluster=o.get("row-cluster", "true") == "true", col_cluster=o.get("col-cluster", "true") == "true")
        for name in ("z-score", "standard-scale"):
            if name in o:
                kw[name.replace("-", "_")] = int(o[name])
        if any(data.shape[i] < 2 and kw[axis + "_cluster"] for i, axis in enumerate(("row", "col"))):
            raise ValueError("Disable clustering on a singleton axis with --row-cluster false or --col-cluster false")
        grid = sns.clustermap(data, **kw)
        fig, ax = grid.fig, grid.ax_heatmap
        for attr, filename, order in (("row", "row", rows), ("col", "column", columns)):
            tree = getattr(grid, "dendrogram_" + attr, None)
            if tree is not None:
                order[:] = tree.reordered_ind
                table(filename + "-linkage", ["left", "right", "distance", "count"], tree.linkage)
    else:
        fig, ax = plt.subplots()
        sns.heatmap(data, ax=ax)
    row_labels = [data.index[i] for i in rows]
    col_labels = [data.columns[i] for i in columns]
    for axis, order, labels in (("row", rows, row_labels), ("column", columns, col_labels)):
        table(axis + "-order", ["order", "index", "label"], ((i, k, label) for i, (k, label) in enumerate(zip(order, labels))))
    displayed = np.ma.filled(ax.collections[0].get_array(), np.nan).reshape(data.shape)
    if not np.isfinite(displayed).any():
        raise ValueError("No finite heatmap cells after scaling. Check constant rows or columns")
    table("matrix", ["id"] + col_labels, ([name] + list(row) for name, row in zip(row_labels, displayed)))
    summary.update(matrix_rows=len(rows), matrix_columns=len(columns))
    return fig


def densities(o, frame, grouping):
    if "weights" in o:
        weights = frame[o["weights"]]
        if (weights < 0).any() or weights.sum() <= 0:
            raise ValueError("Supply nonnegative weights with a positive sum")
        grouping["weights"] = o["weights"]
    return dict(data=frame, x=o["x"], bw_adjust=float(o.get("bw-adjust", "1")),
                cut=float(o.get("cut", "3")), gridsize=int(o.get("gridsize", "200")),
                common_norm=o.get("common-norm", "true") == "true",
                common_grid=o.get("common-grid", "false") == "true", **grouping)


def facets(o, frame, grouping, summary):
    options = densities(o, frame, grouping)
    options["facet_kws"] = {"sharex": o.get("share-x", "false") == "true",
                            "sharey": o.get("share-y", "false") == "true"}
    if "col-wrap" in o:
        options["col_wrap"] = int(o["col-wrap"])
    for key, arg in (("facet-height", "height"), ("aspect", "aspect"), ("line-width", "linewidth")):
        if key in o:
            options[arg] = float(o[key])
    if "hue-order" in o:
        if "hue" not in o:
            raise ValueError("--hue-order requires --hue")
        levels = o["hue-order"].split(",")
        if len(set(levels)) != len(levels) or "" in levels or not set(frame[o["hue"]]).issubset(levels):
            raise ValueError("Include each observed hue group exactly once in --hue-order")
        options["hue_order"] = levels
    if "," in o.get("palette", ""):
        options["palette"] = o["palette"].split(",")
        if len(options["palette"]) != len(options.get("hue_order", frame[o["hue"]].unique())):
            raise ValueError("Supply one --palette color per hue group")
    grid = sns.displot(kind="kde", col=o["facet"], **options)
    legend = grid.legend
    colors = {}
    if legend is not None:
        colors = {mpl.colors.to_rgba(h.get_color()): t.get_text()
                  for h, t in zip(legend.legendHandles, legend.texts) if hasattr(h, "get_color")}
    if legend is not None and o.get("hue") and len(colors) != len(legend.texts):
        raise ValueError("Use distinct hue colors so every plotted density can be attributed to its group")
    curves, limits = [], []
    for panel, ax in grid.axes_dict.items():
        limits.append((panel, *ax.get_xlim(), *ax.get_ylim()))
        for line in ax.lines:
            group = colors.get(mpl.colors.to_rgba(line.get_color()), "")
            curves.extend((panel, group, i, a, b) for i, (a, b) in enumerate(line.get_xydata()))
        if not ax.lines:
            notice("Panel '%s' has no density curve. Verify there are distinct observations within at least one hue group." % panel)
    if not curves:
        raise ValueError("No KDE line in any facet. Supply at least two distinct finite observations in one facet and hue group")
    table("curve", ["facet", "group", "index", "x", "y"], curves)
    table("facet-limits", ["facet", "xmin", "xmax", "ymin", "ymax"], limits)
    summary.update(facets=len(limits), curve_vertices=len(curves), points=0, band_vertices=0)
    return grid.fig


def series(o, frame, summary):
    kind, x, y, hue = o["kind"], o["x"], o.get("y"), o.get("hue")
    cols = list(dict.fromkeys(c for c in (x, y, o.get("weights")) if c))
    numeric(frame, cols)
    usable = np.isfinite(frame[cols]).all(axis=1)
    for level in (hue, o.get("facet")):
        if level:
            usable &= frame[level].ne("")
    excluded = int((~usable).sum())
    if excluded:
        notice("Excluded %d rows with missing or nonfinite plotted values. Inspect the selected columns." % excluded)
    frame = frame.loc[usable]
    if frame.empty:
        raise ValueError("Supply at least one complete, finite observation for the selected columns")
    summary.update(complete_rows=len(frame), excluded_rows=excluded)
    grouping = {"hue": hue} if hue else {}
    if "palette" in o:
        if not hue:
            raise ValueError("--palette requires a --hue column")
        grouping["palette"] = o["palette"]
    if kind == "displot":
        return facets(o, frame, grouping, summary)
    group_for = {}
    if kind == "relplot":
        grid = sns.relplot(data=frame, x=x, y=y, kind="scatter", **grouping)
        fig, ax = grid.fig, grid.ax
    else:
        fig, ax = plt.subplots()
        if kind == "regplot":
            if len(frame) < 2:
                raise ValueError("Supply two or more observations for regression")
            groups = list(frame.groupby(hue, sort=False)) if hue else [("", frame)]
            colors = sns.color_palette(o.get("palette"), n_colors=len(groups)) if hue else [None]
            for (label, part), color in zip(groups, colors):
                if part[x].nunique() <= 1:
                    notice("Regression x is constant in group '%s'. Verify the predictor before interpreting the slope." % label)
                initial = (len(ax.lines), len(ax.collections))
                ci = None if o.get("ci", "95").lower() == "none" else float(o.get("ci", "95"))
                sns.regplot(data=part, x=x, y=y, ci=ci, n_boot=int(o.get("n-boot", "1000")),
                            seed=int(o.get("seed", "0")), truncate=o.get("truncate", "true") == "true",
                            ax=ax, **({"label": label, "color": color} if hue else {}))
                for artist in list(ax.lines)[initial[0]:] + list(ax.collections)[initial[1]:]:
                    group_for[artist] = label
            if hue:
                ax.legend()
        elif kind == "kde":
            sns.kdeplot(ax=ax, **densities(o, frame, grouping))
            if not ax.lines:
                raise ValueError("No KDE line was estimated. Supply at least two distinct finite observations in one group")
        else:
            sns.scatterplot(data=frame, x=x, y=y, ax=ax, **grouping)
            if kind == "qq":
                lo = min(frame[x].min(), frame[y].min())
                hi = max(frame[x].max(), frame[y].max())
                line, = ax.plot([lo, hi], [lo, hi], color=".4", linestyle="--")
                group_for[line] = "identity"
    legend = ax.get_legend()
    legend_colors = {}
    if legend is not None:
        for handle, text in zip(legend.legendHandles, legend.texts):
            if hasattr(handle, "get_color"):
                legend_colors[mpl.colors.to_rgba(handle.get_color())] = text.get_text()
    if kind == "kde" and hue and legend is not None and len(legend_colors) != len(legend.texts):
        raise ValueError("Use distinct hue colors so every plotted density can be attributed to its group")
    curves, bands, points = [], [], []
    for line in ax.lines:
        label = group_for.get(line, legend_colors.get(mpl.colors.to_rgba(line.get_color()), ""))
        curves.extend((label, i, a, b) for i, (a, b) in enumerate(zip(line.get_xdata(), line.get_ydata())))
    for artist in ax.collections:
        if isinstance(artist, PolyCollection):
            for j, path in enumerate(artist.get_paths()):
                bands.extend((group_for.get(artist, ""), j, i, a, b) for i, (a, b) in enumerate(path.vertices))
        elif isinstance(artist, PathCollection):
            coords = artist.get_offsets()
            if len(coords) == 0:
                continue
            labels = frame[hue].tolist() if hue and kind != "regplot" and len(frame) == len(coords) else [group_for.get(artist, "")] * len(coords)
            points.extend((label, i, a, b) for i, (label, (a, b)) in enumerate(zip(labels, coords)))
    table("points", ["group", "index", "x", "y"], points)
    table("curve", ["group", "index", "x", "y"], curves)
    table("band", ["group", "path", "vertex", "x", "y"], bands)
    summary.update(points=len(points), curve_vertices=len(curves), band_vertices=len(bands))
    return fig


def run(request):
    with open(request, encoding="utf-8") as f:
        o = json.load(f)
    if sns.__version__ != o["release"]:
        print("SKIP3. Requested seaborn %s but found %s. Set --python to the matching environment." % (o["release"], sns.__version__))
        return 3
    header = read_header(o["input"])
    selected = [o[k] for k in ("x", "y", "hue", "weights", "facet", "row-label") if k in o] + (o["columns"].split(",") if "columns" in o else [])
    absent = sorted(set(selected) - set(header))
    if absent:
        raise ValueError("Missing input columns %s. Check the TSV header" % ", ".join(absent))
    frame = pd.read_csv(o["input"], sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig")
    info = {"kind": o["kind"], "input_rows": len(frame), "seaborn": sns.__version__, "numpy": np.__version__,
            "scipy": scipy.__version__, "matplotlib": mpl.__version__, "pandas": pd.__version__}
    if "style" in o:
        sns.set_style(o["style"])
    with warnings.catch_warnings(record=True) as observed:
        warnings.simplefilter("always")
        try:
            fig = cluster(o, frame, info) if o["kind"].endswith("map") else series(o, frame, info)
            width, height = fig.get_size_inches()
            fig.set_size_inches(float(o.get("width", width)), float(o.get("height", height)))
            fig.savefig("figure.png", dpi=int(o.get("dpi", "100")))
            plt.close(fig)
        finally:
            for message in dict.fromkeys(str(w.message) for w in observed if issubclass(w.category, (UserWarning, RuntimeWarning)) and not issubclass(w.category, DeprecationWarning)):
                notice(message)
    with open("artists.json", "w", encoding="utf-8") as f:
        json.dump(info, f, sort_keys=True, indent=2)
        f.write("\n")
    return 0


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="omicsmatic-seaborn-") as config:
        os.environ["MPLCONFIGDIR"] = config
        try:
            import numpy as np
            import pandas as pd
            import scipy
            import matplotlib as mpl
            mpl.use("Agg")
            import matplotlib.pyplot as plt
            from matplotlib.collections import PathCollection, PolyCollection
            import seaborn as sns
        except (ImportError, AttributeError, ValueError) as error:
            print("SKIP3. Cannot load the plotting dependencies. Install compatible seaborn, matplotlib, pandas, NumPy and SciPy or supply --python. " + str(error))
            sys.exit(3)
        try:
            sys.exit(run(sys.argv[1]))
        except (OSError, ValueError, TypeError, KeyError, RuntimeError, IndexError, np.linalg.LinAlgError) as error:
            print("FAIL2. " + str(error) + ". Check the input and selected plotting options.")
            sys.exit(2)
