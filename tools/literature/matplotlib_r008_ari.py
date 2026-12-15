"""Reproduce the R008 author-image measurement or the independent public lung-core experiment."""
import argparse
import base64
import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path

K_VALUES = tuple(range(10, 101, 5))


def verify(path, expected):
    checksum = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(2**20), b""):
            checksum.update(block)
    if checksum.hexdigest() != expected:
        raise ValueError(f"Unexpected source checksum for {path}")


def author_colors(path, out):
    verify(path, "03294a354519e5f9932edb73a83c36f279cfb499540e93db4a914cb19a492245")
    cell = json.loads(path.read_bytes())["cells"][42]
    if cell["execution_count"] != 8:
        raise ValueError("Expected the recorded heatmap in notebook execution 8")
    image = out / "author-ARI.png"
    image.write_bytes(base64.b64decode(cell["outputs"][0]["data"]["image/png"]))
    verify(image, "d352a109fa491762fba1ad4544746eadedcc346ef2b9e5e7a89bbb46b0d1039a")
    return decode_authors_png(image, out / "R008-published-color-bins.tsv")


def cell_assignments(path):
    import h5py
    import numpy as np
    import phenograph

    verify(path, "0a632865f2fa023c5561f8800a9a8681704e4af064fc11e2421dc9e96506b880")

    def strings(group):
        if isinstance(group, h5py.Group):
            return group["categories"][()].astype(str)[group["codes"][()]]
        return group[()].astype(str)

    with h5py.File(path) as atlas:
        obs = atlas["obs"]
        image = "s293_c001_v001_r001_reg001.ome.tiff"
        ix = np.flatnonzero(strings(obs["Image"]) == image)
        ids = strings(obs[obs.attrs["_index"]])[ix]
        if len(ix) != 6373 or not np.all(strings(obs["cores"])[ix] == "1A"):
            raise ValueError("Expected the complete 6,373-cell imaging core 1A")
        pcs = atlas["obsm"]["X_pca"][()][ix]
    if pcs.shape != (6373, 26) or not np.isfinite(pcs).all():
        raise ValueError("Invalid principal component coordinates")
    labels = []
    with tempfile.TemporaryDirectory() as temporary:
        original = Path.cwd()
        try:
            os.chdir(temporary)
            for k in K_VALUES:
                communities, _, _ = phenograph.cluster(pcs, k=k, n_jobs=1)
                labels.append(communities)
        finally:
            os.chdir(original)
    return ids, np.column_stack(labels)


def decode_authors_png(path, output):
    import numpy as np
    from PIL import Image
    from matplotlib import colormaps

    pixels = np.asarray(Image.open(path).convert("RGB"), dtype="uint32")
    palette = np.rint(colormaps["coolwarm"](np.arange(256))[:, :3] * 255).astype("uint32")
    weights = np.asarray([65536, 256, 1], dtype="uint32")
    colors = palette @ weights
    packed = pixels @ weights
    bins = {int(color): i for i, color in enumerate(colors)}
    if len(bins) != 256:
        raise ValueError("Expected a distinct RGB value for each coolwarm bin")
    valid = np.isin(packed, colors)
    runs = []
    for y, row in enumerate(valid):
        changes = np.flatnonzero(np.diff(np.r_[False, row, False]))
        for x0, x1 in changes.reshape(-1, 2):
            if x1 - x0 >= 150:
                runs.append((int(x1 - x0), int(x0), int(x1), y))
    width, x0, x1, _ = max(runs)
    yy = [y for w, a, b, y in runs if (w, a, b) == (width, x0, x1)]
    y0, y1 = min(yy), max(yy) + 1
    if (y1 - y0 != len(yy)) or abs((y1 - y0) - width) > 2:
        raise ValueError(f"Could not recover square data axes from artist colors: {(x0,x1,y0,y1)}")
    labels = np.arange(10, 101, 5)
    squares = np.empty((len(labels), len(labels)), dtype=int)
    with output.open("w", newline="", encoding="utf-8") as file:
        wr = csv.writer(file, delimiter="\t", lineterminator="\n")
        wr.writerow(["row_k", "column_k", "color_bin", "lower_bound", "upper_bound", "value_for_rendering", "rgb"])
        for i, label_y in enumerate(labels):
            # The extra invert_yaxis call places the first row at the bottom.
            y = int(y1 - (i + 0.5) * (y1 - y0) / len(labels))
            for j, label_x in enumerate(labels):
                x = int(x0 + (j + 0.5) * width / len(labels))
                rgb = int(packed[y, x])
                if not np.all(packed[y - 3:y + 4, x - 3:x + 4] == rgb):
                    raise ValueError("Nonuniform center of a source-data cell")
                idx = bins[rgb]
                squares[i, j] = idx
                low, high = idx / 256, (idx + 1) / 256
                value = 1.0 if i == j else (low + high) / 2
                wr.writerow([label_y, label_x, idx, low, high, value, f"#{rgb:06x}"])
    if not np.array_equal(squares, squares.T) or not np.all(squares.diagonal() == 255):
        raise ValueError("Source figure violates ARI symmetry or its unit diagonal")
    return {"image_pixels": [int(x) for x in pixels.shape[:2]], "axes_x_half_open": [x0, x1],
            "axes_y_half_open": [y0, y1], "cells_checked": int(squares.size),
            "color_bins_used": int(np.unique(squares).size), "min_bin": int(squares.min()),
            "max_bin": int(squares.max()), "numeric_interval_width": 1 / 256,
            "symmetric_cells": int((squares == squares.T).sum()), "unit_diagonal": int(len(labels))}


def numerical_panel(path, out):
    import numpy as np
    from sklearn.metrics import adjusted_rand_score

    ids, labels = cell_assignments(path)
    with (out / "R008-region-assignments.tsv").open("w", newline="", encoding="utf-8") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell_id", *K_VALUES])
        writer.writerows([cell, *values] for cell, values in zip(ids, labels))
    matrix = np.empty((len(K_VALUES), len(K_VALUES)))
    with (out / "R008-region-ari.tsv").open("w", newline="", encoding="utf-8") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["row_k", "column_k", "ari"])
        for i, row in enumerate(K_VALUES):
            for j, column in enumerate(K_VALUES):
                value = float(adjusted_rand_score(labels[:, i], labels[:, j]))
                matrix[i, j] = value
                writer.writerow([row, column, repr(value)])
    if not np.array_equal(matrix, matrix.T) or not np.all(matrix.diagonal() == 1):
        raise ValueError("Agreement matrix must be symmetric with a unit diagonal")
    return {"cells": len(ids), "features": 26, "k": list(K_VALUES),
            "minimum_ari": float(matrix.min()), "maximum_ari": float(matrix.max())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("author-colors", "region"))
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False)
    if args.operation == "author-colors":
        result = author_colors(args.input, args.out)
    else:
        result = numerical_panel(args.input, args.out)
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
