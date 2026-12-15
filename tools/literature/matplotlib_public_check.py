"""Compare a Matplotlib matrix heatmap or annotated scatter with direct original artist calls.

Run with the selected Matplotlib Python. Input is a UTF-8 TSV or gzip TSV. The output
directory must be new. Supply --jar to exercise the public CLI; omit it for a direct control.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


def table(path):
    with (gzip.open(str(path), "rt", encoding="utf-8-sig", newline="") if path.suffix == ".gz"
          else path.open(encoding="utf-8-sig", newline="")) as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8")


def direct(a, req):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    if mpl.__version__ != a.expected_version:
        raise ValueError("Use the specified original Matplotlib Python.")
    mpl.rcdefaults()
    mpl.rcParams["svg.hashsalt"] = "OmicsMatic"
    mpl.rcParams["svg.fonttype"] = a.svg_fonttype
    if "text.parse_math" in mpl.rcParams:
        mpl.rcParams["text.parse_math"] = False
    fig, ax = plt.subplots(figsize=(a.width, a.height), dpi=a.dpi)
    rows = table(a.input)
    expected = []
    if a.kind == "heatmap":
        xs = list(OrderedDict.fromkeys(row[a.x] for row in rows))
        ys = list(OrderedDict.fromkeys(row[a.y] for row in rows))
        matrix = {(row[a.y], row[a.x]): float(row[a.value]) for row in rows}
        if len(matrix) != len(rows) or len(matrix) != len(xs) * len(ys):
            raise ValueError("Direct control expects exactly one value per x/y pair.")
        values = np.asarray([[matrix[y, x] for x in xs] for y in ys])
        artist = ax.pcolormesh(values, cmap=a.cmap, vmin=a.vmin, vmax=a.vmax, shading="flat")
        ax.set_xticks(np.arange(len(xs)) + .5)
        ax.set_yticks(np.arange(len(ys)) + .5)
        ax.set_xticklabels(xs)
        ax.set_yticklabels(ys)
        if req["square"]:
            ax.set_aspect("equal")
        ax.invert_yaxis()
        if req["colorbar"]:
            fig.colorbar(artist, ax=ax)
        fig.canvas.draw()
        colors = artist.get_facecolors().reshape(len(ys), len(xs), 4)
        actual = np.asarray(artist.get_array()).reshape(len(ys), len(xs))
        for row in rows:
            i, j = ys.index(row[a.y]), xs.index(row[a.x])
            expected.append({"x": j + .5, "y": i + .5, "x_label": row[a.x], "y_label": row[a.y],
                             "value": float(actual[i, j]), "artist": "QuadMesh",
                             "color": mpl.colors.to_hex(colors[i, j], keep_alpha=True)})
    else:
        xs, ys = [float(r[a.x]) for r in rows], [float(r[a.y]) for r in rows]
        artist = ax.scatter(xs, ys)
        for i, row in enumerate(rows):
            lab = row[a.label]
            out = {"x": xs[i], "y": ys[i], "artist": "PathCollection", "label": "", "label_x": "", "label_y": ""}
            if lab.strip():
                tx = float(row[a.label_x]) if a.label_x else xs[i]
                ty = float(row[a.label_y]) if a.label_y else ys[i]
                mark = ax.text(tx, ty, lab)
                out["label"], (out["label_x"], out["label_y"]) = mark.get_text(), mark.get_position()
            expected.append(out)
    ax.set_xlabel(a.xlabel if a.xlabel is not None else a.x)
    ax.set_ylabel(a.ylabel if a.ylabel is not None else a.y)
    ax.set_title(a.title)
    if a.xmin is not None:
        ax.set_xlim(a.xmin, a.xmax)
    if a.ymin is not None:
        ax.set_ylim(a.ymin, a.ymax)
    if req["invert-x"]:
        ax.invert_xaxis()
    if req["invert-y"]:
        ax.invert_yaxis()
    metadata = {"Date": None} if a.format == "svg" else {"CreationDate": None} if a.format == "pdf" else {}
    img = a.out / ("direct." + a.format)
    fig.savefig(str(img), format=a.format, dpi=a.dpi, metadata=metadata)
    summary = {"rows": len(expected), "matplotlib": mpl.__version__, "numpy": np.__version__,
               "input_sha256": sha(a.input), "figure_sha256": sha(img),
               "xlim": list(ax.get_xlim()), "ylim": list(ax.get_ylim())}
    plt.close(fig)
    dump(a.out / "direct.json", summary)
    return expected, summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind", choices=("heatmap", "scatter"))
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--expected-version", required=True)
    engine = p.add_mutually_exclusive_group()
    engine.add_argument("--jar", type=Path)
    engine.add_argument("--worker", type=Path)
    p.add_argument("--java", default="java")
    for key in ["x", "y"]:
        p.add_argument("--" + key, required=True)
    for key in ["value", "label", "label-x", "label-y", "xlabel", "ylabel"]:
        p.add_argument("--" + key)
    for key in ["vmin", "vmax", "xmin", "xmax", "ymin", "ymax"]:
        p.add_argument("--" + key, type=float)
    for key, default in [("colorbar", "true"), ("square", "false"), ("invert-x", "false"), ("invert-y", "false")]:
        p.add_argument("--" + key, choices=("true", "false"), default=default)
    p.add_argument("--title", default="")
    p.add_argument("--cmap", default="viridis")
    p.add_argument("--format", choices=("svg", "png", "pdf"), default="svg")
    p.add_argument("--svg-fonttype", choices=("none", "path"), default="path")
    p.add_argument("--width", type=float, default=6.4)
    p.add_argument("--height", type=float, default=4.8)
    p.add_argument("--dpi", type=int, default=100)
    a = p.parse_args()
    if (a.kind == "heatmap" and not a.value) or (a.kind == "scatter" and not a.label):
        p.error("Heatmap requires --value; annotated scatter requires --label.")
    if any((lo is None) != (hi is None) for lo, hi in
           [(a.xmin, a.xmax), (a.ymin, a.ymax), (a.label_x, a.label_y)]):
        p.error("Supply both bounds or both label coordinate fields.")
    a.out.mkdir(parents=True)
    os.environ["MPLCONFIGDIR"] = str((a.out / "direct-config").resolve())
    request = {k.replace("_", "-"): v for k, v in vars(a).items() if v is not None and
               k not in ("java", "jar", "worker", "out", "input")}
    if a.kind != "heatmap":
        for key in ["cmap", "square", "colorbar", "vmin", "vmax"]:
            request.pop(key, None)
    for k in ["colorbar", "square", "invert-x", "invert-y"]:
        if k in request:
            request[k] = request[k] == "true"
    if not request["title"]:
        request.pop("title")
    request["input"] = str(a.input.resolve())
    expected, info = direct(a, request)
    if not (a.jar or a.worker):
        return
    dest = (a.out / "packaged").resolve()
    if a.jar:
        args = [a.java, "-jar", str(a.jar.resolve()), "matplotlib", "render-original", "--python", sys.executable,
                "--out", str(dest), "--no-config", "--no-log"]
        for k, v in request.items():
            if k == "svg-fonttype" and a.format != "svg":
                continue
            args.extend(["--" + k, str(v).lower() if isinstance(v, bool) else str(v)])
    else:
        request.update({"x-type": "category" if a.kind == "heatmap" else "numeric",
                        "y-type": "category" if a.kind == "heatmap" else "numeric", "legend": False})
        config = (a.out / "request.json").resolve()
        dump(config, request)
        dest.mkdir()
        args = [sys.executable, str(a.worker.resolve()), str(config), str(dest)]
    with (a.out / "command.log").open("w", encoding="utf8") as log:
        subprocess.check_call(args, cwd=str(a.out), stdout=log, stderr=subprocess.STDOUT)
    runtime = json.loads((dest / "runtime.json").read_text(encoding="utf8"))
    artists = table(dest / "artists.tsv")
    if runtime["matplotlib_version"] != a.expected_version or len(artists) != len(expected):
        raise ValueError("Runtime release or artist count differs.")
    largest = 0.0
    labels = 0
    for num, (ref, actual) in enumerate(zip(expected, artists), 1):
        if int(actual["row"]) != num:
            raise ValueError("Source row order changed.")
        for key, value in ref.items():
            if isinstance(value, str):
                if actual[key] != value:
                    raise ValueError("Artist field differs in row {}: {}".format(num, key))
            else:
                largest = max(largest, abs(float(actual[key]) - value))
        labels += int(bool(actual.get("label", "")))
    actual_figure = sha(dest / ("plot." + a.format))
    assert runtime["artists_sha256"] == sha(dest / "artists.tsv")
    assert runtime["xlim"] == info["xlim"] and runtime["ylim"] == info["ylim"]
    result = dict(info, max_abs_artist_coordinate_or_value=float(largest), labels=labels,
                  exact_graphic_bytes=(actual_figure == info["figure_sha256"]),
                  rows_checked=len(artists), artist_sha256=runtime["artists_sha256"], format=a.format)
    if a.jar:
        result["jar_sha256"] = sha(a.jar)
    dump(a.out / "comparison.json", result)
    if largest > 1e-12 or not result["exact_graphic_bytes"]:
        raise ValueError("Direct original and packaged figure differ. See comparison.json.")


if __name__ == "__main__":
    main()
