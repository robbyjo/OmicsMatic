# SPDX-License-Identifier: GPL-3.0-or-later
"""Call the original steinbock console commands and reject silently incomplete batches."""
import argparse
import csv
import hashlib
import importlib.metadata
import math
import re
import sys
from pathlib import Path


class Unavailable(Exception):
    """An input, software edition or optional runtime is unavailable."""


def options():
    parser = argparse.ArgumentParser()
    parser.add_argument("--operation", required=True, choices=("preprocess", "mesmer", "intensities", "regionprops", "neighbors"))
    parser.add_argument("--edition", choices=("0.16.3", "0.16.4"), default="0.16.3")
    for name in ("raw", "images", "masks", "panel", "model"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--aggregation", choices=("sum", "min", "max", "mean", "median", "std", "var"), default="mean")
    parser.add_argument("--properties")
    parser.add_argument("--neighbor-type", choices=("centroids", "borders", "expansion"))
    parser.add_argument("--metric", default="euclidean")
    parser.add_argument("--dmax", type=float)
    parser.add_argument("--kmax", type=int)
    parser.add_argument("--hpf", type=float)
    parser.add_argument("--pixel-size", type=float, default=1)
    parser.add_argument("--type", default="whole-cell", choices=("whole-cell", "nuclear"))
    args = parser.parse_args()
    for n in ("hpf", "dmax"):
        v = getattr(args, n)
        if v is not None and (not math.isfinite(v) or v < 0):
            parser.error("--" + n + " must be finite and nonnegative")
    if not math.isfinite(args.pixel_size) or args.pixel_size <= 0 or (args.kmax is not None and args.kmax <= 0):
        parser.error("--pixel-size and --kmax must be positive")
    return args


def invoke(args):
    from steinbock._cli import steinbock_cmd_group
    steinbock_cmd_group.main(args=list(map(str, args)), prog_name="steinbock", standalone_mode=False)


def check_csv(path, mode, mask, channels):
    import numpy as np
    from steinbock import io
    ids = set(map(int, np.unique(io.read_mask(mask)))) - {0}
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if mode == "neighbors":
            if fields != ["Object", "Neighbor", "Distance"]:
                raise ValueError("Invalid neighbor columns in " + path.name)
            for row in reader:
                if int(row["Object"]) not in ids or int(row["Neighbor"]) not in ids:
                    raise ValueError("Unknown neighbor object in " + path.name)
        else:
            if fields[:1] != ["Object"] or (channels is not None and fields[1:] != channels):
                raise ValueError("Unexpected measurement columns in " + path.name)
            found = [int(row["Object"]) for row in reader]
            if len(found) != len(ids) or set(found) != ids:
                raise ValueError("Missing, unexpected or repeated object IDs in " + path.name)


def measure(a, dest):
    from steinbock import io
    mode = a.operation
    channels = None
    if mode == "neighbors":
        masks = io.list_mask_files(a.masks)
        bases = masks
        cmd = ["measure", mode, "--masks", a.masks, "--type", a.neighbor_type, "--metric", a.metric, "-o", dest]
        for param, value in [("--dmax", a.dmax), ("--kmax", a.kmax)]:
            if value is not None:
                cmd.extend([param, value])
    else:
        bases = io.list_image_files(a.images)
        masks = [io._as_path_with_suffix(a.masks / p.name, ".tiff") for p in bases]
        absent = next((p for p in masks if not p.is_file()), None)
        if absent is not None:
            raise Unavailable("Supply the matching mask " + str(absent))
        cmd = ["measure", mode, "--img", a.images, "--masks", a.masks, "-o", dest]
        if mode == "intensities":
            channels = list(map(str, io.read_panel(a.panel)["name"]))
            cmd.extend(["--panel", a.panel, "--aggr", a.aggregation])
        elif a.properties:
            requested = a.properties.split(",")
            if any(not re.fullmatch("[A-Za-z][A-Za-z0-9_]*", p) for p in requested):
                raise ValueError("Use comma-separated scikit-image property names")
            cmd.extend(requested)
    if not bases:
        raise Unavailable("Supply .tiff images or masks for " + mode)
    expected = [io._as_path_with_suffix(dest / p.name, ".csv") for p in bases]
    if len(set(expected)) != len(expected):
        raise ValueError("Several inputs would produce the same output filename")
    invoke(cmd)
    for path, mask in zip(expected, masks):
        if not path.is_file():
            raise ValueError("Original batch omitted " + path.name + "; check the image, mask and original.log")
        check_csv(path, mode, mask, channels)
    return expected


def preprocess(a, dest):
    from steinbock.preprocessing import imc
    if not imc.imc_available:
        raise Unavailable("Install the selected steinbock[imc] edition with readimc")
    mcd = list(imc.list_mcd_files(a.raw, unzip=False))
    txt = list(imc.list_txt_files(a.raw, unzip=False))
    if not mcd and not txt:
        raise Unavailable("Supply a directory of unpacked original .mcd or IMC .txt files with --raw")
    panel = a.panel
    files = []
    if panel is None:
        panel = dest / "panel.csv"
        invoke(["preprocess", "imc", "panel", "--mcd", a.raw, "--txt", a.raw, "--no-unzip", "-o", panel])
        files.append(panel)
    images = dest / "img"
    info = dest / "images.csv"
    cmd = ["preprocess", "imc", "images", "--mcd", a.raw, "--txt", a.raw, "--no-unzip", "--strict", "true",
           "--panel", panel, "--imgout", images, "--infoout", info]
    if a.hpf is not None:
        cmd.extend(["--hpf", a.hpf])
    invoke(cmd)
    from readimc import MCDFile
    from collections import Counter
    expected = Counter()
    for path in mcd:
        with MCDFile(path) as obj:
            for slide in obj.slides:
                expected.update((path.name, str(acq.id)) for acq in slide.acquisitions)
    with info.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    generated = sorted(images.glob("*.tiff"))
    actual = Counter()
    txt_seen = Counter()
    for row in rows:
        if row["source_file"].lower().endswith(".mcd"):
            actual[(row["source_file"], str(int(float(row["acquisition_id"]))))] += 1
            if row.get("recovery_file"):
                txt_seen[row["recovery_file"]] += 1
        else:
            txt_seen[row["source_file"]] += 1
    if not rows or actual != expected or txt_seen != Counter(path.name for path in txt):
        raise ValueError("Original IMC extraction omitted or repeated source acquisitions; see original.log")
    if sorted(row["image"] for row in rows) != sorted(path.name for path in generated):
        raise ValueError("Image inventory disagrees with original IMC metadata; see original.log")
    check_tiffs(generated)
    return files + [info] + generated


def check_tiffs(paths):
    import tifffile
    for path in paths:
        with tifffile.TiffFile(path) as tif:
            if not tif.pages or min(tif.series[0].shape) < 1:
                raise ValueError("Invalid original TIFF " + path.name)


def segment(a, dest):
    from steinbock import io
    from steinbock.segmentation import deepcell
    if not deepcell.deepcell_available:
        raise Unavailable("Provide a compatible steinbock[deepcell] environment and permitted local Mesmer model")
    if not a.model.exists():
        raise Unavailable("Supply a local Mesmer model with --model")
    images = io.list_image_files(a.images)
    if not images:
        raise Unavailable("Supply .tiff images for Mesmer")
    expected = [io._as_path_with_suffix(dest / p.name, ".tiff") for p in images]
    if len(set(expected)) != len(expected):
        raise ValueError("Several images would produce the same mask filename")
    invoke(["segment", "deepcell", "--app", "mesmer", "--model", a.model, "--img", a.images, "--panel", a.panel,
            "--pixelsize", a.pixel_size, "--type", a.type, "-o", dest])
    if not all(p.is_file() for p in expected):
        raise ValueError("Original segmentation omitted input images; see original.log")
    check_tiffs(expected)
    return expected


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    a = options()
    try:
        edition = importlib.metadata.version("steinbock")
    except importlib.metadata.PackageNotFoundError as e:
        raise Unavailable("Install steinbock==" + a.edition + " in the selected Python environment") from e
    if edition != a.edition:
        raise Unavailable("Select a Python environment with steinbock==" + a.edition + "; found " + edition)
    dest = Path("data")
    dest.mkdir()
    if a.operation == "preprocess":
        files = preprocess(a, dest)
    elif a.operation == "mesmer":
        files = segment(a, dest)
    else:
        files = measure(a, dest)
    with Path("outputs.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["file", "sha256"])
        for path in files:
            writer.writerow([path.as_posix(), digest(path)])
    with Path("runtime.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["key", "value"])
        for item in [("steinbock", edition), ("operation", a.operation), ("files", len(files)),
                     ("python", sys.version.split()[0]), ("scikit-image", importlib.metadata.version("scikit-image"))]:
            writer.writerow(item)


if __name__ == "__main__":
    try:
        main()
    except (Unavailable, ImportError) as exc:
        print("SKIP3. " + str(exc), file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print("FAIL2. " + str(exc), file=sys.stderr)
        sys.exit(2)
