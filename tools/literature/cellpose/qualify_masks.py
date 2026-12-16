"""Check the packaged Java mask operations against original Cellpose and scikit-image."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import tifffile
from cellpose.metrics import average_precision
from skimage.segmentation import expand_labels


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as inp:
        for block in iter(lambda: inp.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as table:
        return list(csv.DictReader(table, delimiter="\t"))


def compact(labels):
    ids = np.unique(labels[labels > 0])
    out = np.zeros(labels.shape, np.int32)
    positive = labels > 0
    out[positive] = 1 + np.searchsorted(ids, labels[positive])
    return out


def run(jar, operation, destination, *flags):
    subprocess.run(["java", "-jar", str(jar), "cellpose", operation, "--no-log", "--no-config",
                    "--out", str(destination), *map(str, flags)], check=True)


def compare(jar, reference, prediction, destination):
    truth = tifffile.imread(reference)
    pred = tifffile.imread(prediction)
    thresholds = [0.25, 0.41, 0.5, 0.75, 0.9]
    run(jar, "compare", destination, "--prediction", prediction, "--reference", reference,
        "--thresholds", ",".join(map(str, thresholds)))
    scores = rows(destination / "scores.tsv")
    ap, tp, fp, fn = average_precision(compact(truth), compact(pred), threshold=thresholds)
    assert len(scores) == len(thresholds)
    for i, r in enumerate(scores):
        assert float(r["iou_threshold"]) == thresholds[i]
        assert tuple(int(r[k]) for k in ["tp", "fp", "fn"]) == (tp[i], fp[i], fn[i])
        assert np.isclose(float(r["average_precision"]), ap[i], atol=1e-7, rtol=0, equal_nan=True)
    actual = {}
    for r in rows(destination / "overlaps.tsv"):
        key = (int(r["reference_label"]), int(r["prediction_label"]))
        assert key not in actual
        actual[key] = (int(r["intersection_pixels"]), int(r["union_pixels"]), float(r["iou"]))
    areas = [{int(k): int(v) for k, v in zip(*np.unique(a[a > 0], return_counts=True))} for a in [truth, pred]]
    both = (truth > 0) & (pred > 0)
    keys, counts = np.unique(np.stack([truth[both], pred[both]], axis=1), axis=0, return_counts=True)
    assert len(keys) == len(actual)
    for (a, b), n in zip(keys, counts):
        a, b, n = int(a), int(b), int(n)
        union = areas[0][a] + areas[1][b] - n
        assert actual[a, b] == (n, union, n / union)
    objects = rows(destination / "objects.tsv")
    assert len(objects) == sum(len(v) for v in areas)
    for r in objects:
        side = 0 if r["mask"] == "reference" else 1
        assert int(r["area_pixels"]) == areas[side][int(r["label"])]
    matches = rows(destination / "matches.tsv")
    for i, t in enumerate(thresholds):
        records = [r for r in matches if float(r["iou_threshold"]) == t]
        assert len(records) == tp[i] == len({r["prediction_label"] for r in records}) == len({r["reference_label"] for r in records})
        assert all(actual[int(r["reference_label"]), int(r["prediction_label"])][2] == float(r["iou"]) >= t for r in records)
    return {"reference_sha256": digest(reference), "prediction_sha256": digest(prediction),
            "reference_objects": len(areas[0]), "predicted_objects": len(areas[1]),
            "overlapping_label_pairs": len(keys), "scores": scores}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--prediction", required=True, type=Path, nargs="+")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    summary = {"package_sha256": digest(args.jar), "comparisons": [], "expansion": []}
    for index, prediction in enumerate(args.prediction):
        result = compare(args.jar, args.reference, prediction, args.out / f"comparison-{index}")
        summary["comparisons"].append(result)
    cases = [("measured", args.reference, [0, 1, 2.5, 10])]
    # Exercise the unsigned TIFF range, tie ordering and anisotropic image dimensions.
    for name, labels in [("sparse32", np.array([[0, 4000000000, 0], [90000, 0, 0]], np.uint32)),
                         ("empty", np.zeros((4, 17), np.uint16))]:
        test = args.out / (name + ".tif")
        tifffile.imwrite(test, labels, photometric="minisblack")
        cases.append((name, test, [0, 1, 1.5, 10]))
    diagonal = args.out / "diagonal.tif"
    seeds = np.zeros((3, 4), np.uint16)
    seeds[0, 0] = 42
    tifffile.imwrite(diagonal, seeds, photometric="minisblack")
    boundary = float(np.sqrt(13))
    cases.append(("diagonal", diagonal, [float(np.nextafter(boundary, 0)), boundary]))
    for name, path, radii in cases:
        labels = tifffile.imread(path)
        for radius in radii:
            dest = args.out / f"expand-{name}-{radius}"
            run(args.jar, "expand-labels", dest, "--labels", path, "--distance", radius)
            observed = tifffile.imread(dest / "expanded.tif")
            reference = expand_labels(labels, distance=radius)
            assert np.array_equal(observed, reference)
            summary["expansion"].append({"case": name, "distance": radius,
                    "pixels": int(labels.size), "pixels_added": int(np.count_nonzero(observed) - np.count_nonzero(labels)),
                    "pixel_disagreements": 0})
    (args.out / "aggregate.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
