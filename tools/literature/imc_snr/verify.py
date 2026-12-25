#!/usr/bin/env python3
"""Check P040 against direct R controls, the XDR label arrays and two packaged CLIs."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
import prepare

OTSU = "049485512861c638ef9a81363d07514292b456536453f4a508f6eae2a7a9ac44"


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare(a, b, context):
    # Non-finite values must match by kind. The tolerance only covers rounding
    # in nonnegative sums from the three numerical implementations.
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    require(np.allclose(a, b, atol=0, rtol=2e-12, equal_nan=True), context)
    good = np.isfinite(b) & (b != 0)
    return float(np.max(np.abs((a[good] - b[good]) / b[good]), initial=0))


def stats(x, labels, ids, threshold):
    count = np.bincount(labels)[ids]
    if np.isnan(threshold):
        require(x.max() == x.min(), "Unexpected undefined threshold")
        zeros = np.zeros(len(count), dtype=int)
        nan = np.full(len(count), np.nan)
        return (count, zeros, zeros, nan, nan, nan), np.full(len(count), "CONSTANT")

    def group(selected):
        keys = labels[selected]
        n = np.bincount(keys, minlength=ids[-1] + 1)[ids]
        total = np.bincount(keys, weights=x[selected], minlength=ids[-1] + 1)[ids]
        return n, total / n

    with np.errstate(invalid="ignore", divide="ignore"):
        foreground, signal = group(x > threshold)
        background, noise = group(x <= threshold)
        ratio = signal / noise
    status = np.select([foreground == 0, background == 0, noise == 0],
                       ["NO_SIGNAL", "NO_NOISE", "ZERO_NOISE"], default="OK")
    return (count, foreground, background, signal, noise, ratio), status


def audit(args):
    require(digest(args.otsu) == OTSU, "Wrong EBImage source")
    prepare.verify(args.images, prepare.IMAGES_SHA256)
    prepare.verify(args.masks, prepare.MASKS_SHA256)
    require(not args.java.samefile(args.other), "Supply separate package outputs")
    outputs = {}
    for name in ["planes.tsv", "cells.tsv.gz", "markers.tsv", "analysis-status.json", "WARNINGS.md"]:
        outputs[name] = digest(args.java / name)
        require(outputs[name] == digest(args.other / name), "Package mismatch in " + name)
    require(json.loads((args.java / "analysis-status.json").read_text()) ==
            {"status": "completed-with-warnings", "exit_code": 0}, "Check completion status")
    planes = table(args.java / "planes.tsv")
    reference = [x for path in args.reference for x in table(path)]
    require(len(planes) == len(reference) == args.limit * prepare.CHANNELS, "Plane count")
    plane_counts, cell_counts = Counter(), Counter()
    pixels = cells = empty = 0
    plane_error = cell_error = 0.
    threshold_error = 0.
    number_different = 0
    columns = ["pixels", "signal_pixels", "noise_pixels", "signal_mean", "noise_mean", "snr"]
    with gzip.open(args.masks, "rb") as masks:
        prepare.start(masks)
        for i in range(prepare.FIELDS):
            prepare.field(masks, i == 0, False)
        names = prepare.names(masks)
    with (gzip.open(args.images, "rb") as images, gzip.open(args.masks, "rb") as masks,
          pd.read_csv(args.java / "cells.tsv.gz", sep="\t", iterator=True,
                      keep_default_na=False, na_values=["NaN"], float_precision="round_trip") as reader):
        prepare.start(images)
        prepare.start(masks)
        for i, roi in enumerate(names[:args.limit]):
            panel, markers = prepare.field(images, i == 0, True)
            mask = prepare.field(masks, i == 0, False)
            require(mask.shape == panel.shape[1:], "Geometry " + roi)
            labels = mask.ravel()
            ids = np.flatnonzero(np.bincount(labels)[1:]) + 1
            n = len(ids)
            cells += n
            empty += int(n == 0)
            if n:
                block = reader.read(n * len(markers))
                require(len(block) == n * len(markers) and (block.image_id == roi).all(), "Cell rows " + roi)
                require(np.array_equal(block.cell_id, np.tile(ids, len(markers))), "Labels " + roi)
                require(np.array_equal(block.marker, np.repeat(markers, n)), "Markers " + roi)
                data = block[columns].to_numpy(dtype=float).T
                statuses = block.status.to_numpy()
                cuts = block.threshold.to_numpy()
            for j, marker in enumerate(markers):
                index = i * len(markers) + j
                result, control = planes[index], reference[index]
                key = f"{roi} / {marker}"
                require(result["image_id"] == control["image_id"] == roi
                        and int(control["page"]) == j + 1 and result["marker"] == marker, key)
                pixels += labels.size
                threshold, target = float(result["threshold"]), float(control["threshold"])
                threshold_error = max(threshold_error, compare(threshold, target, key + " cutoff"))
                number_different += int(threshold != target and not math.isnan(target))
                plane_error = max(plane_error, compare([result[k] for k in columns],
                                                       [control[k] for k in columns], key + " R"))
                status = ("CONSTANT" if math.isnan(target) else "NO_SIGNAL" if int(control["signal_pixels"]) == 0
                          else "NO_NOISE" if int(control["noise_pixels"]) == 0
                          else "ZERO_NOISE" if float(control["noise_mean"]) == 0 else "OK")
                require(status == result["status"], key + " plane status")
                plane_counts[status] += 1
                if not n:
                    continue
                expected, states = stats(panel[j].ravel(), labels, ids, target)
                part = slice(j * n, (j + 1) * n)
                require(np.array_equal(states, statuses[part]), key + " cell status")
                require(np.all(cuts[part] == threshold) or
                        (math.isnan(threshold) and np.isnan(cuts[part]).all()), key + " cell threshold")
                cell_counts.update(statuses[part])
                cell_error = max(cell_error, compare(data[:, part], expected, key + " cells"))
            if (i + 1) % 20 == 0:
                print("Checked", i + 1, "fields", flush=True)
        try:
            require(reader.read(1).empty, "Unexpected extra cells")
        except StopIteration:
            pass
        if args.limit == prepare.FIELDS:
            require(prepare.names(images) == names, "Image release order")
    summaries = table(args.java / "markers.tsv")
    require([r["marker"] for r in summaries] == markers, "Summary panel")
    for index, item in enumerate(summaries):
        rows = reference[index::len(markers)]
        ratios = np.array([float(row["snr"]) for row in rows])
        signal = np.mean([float(row["signal_mean"]) for row in rows])
        finite = ratios[np.isfinite(ratios)]
        require(int(item["images"]) == len(ratios) and int(item["finite"]) == finite.size, item["marker"])
        expected = [ratios.mean(), np.log2(ratios.mean()), finite.mean() if finite.size else np.nan,
                    signal, np.log2(signal)]
        compare([item[k] for k in ["mean_snr", "log2_mean_snr", "finite_mean_snr",
                                    "mean_signal", "log2_mean_signal"]], expected, item["marker"])
    return dict(fields=args.limit, planes=len(planes), pixels=pixels, marker_count=len(markers),
                labels=cells, cell_marker_pairs=sum(cell_counts.values()), empty_masks=empty,
                plane_status=plane_counts, cell_status=cell_counts, markers=summaries,
                nonidentical_thresholds=number_different,
                maximum_relative_error=dict(threshold=threshold_error, planes=plane_error, cells=cell_error),
                outputs=outputs, dependencies=dict(numpy=np.__version__, pandas=pd.__version__,
                                                   tifffile=tifffile.__version__))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("images", "masks", "otsu", "java", "other", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--reference", type=Path, nargs="+", required=True, help="Ordered reference.R TSVs")
    parser.add_argument("--limit", type=int, default=prepare.FIELDS)
    args = parser.parse_args()
    if not 1 <= args.limit <= prepare.FIELDS or args.out.exists():
        parser.error("Specify a new output file and 1 to 352 fields")
    result = audit(args)
    with args.out.open("x", encoding="utf8") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
