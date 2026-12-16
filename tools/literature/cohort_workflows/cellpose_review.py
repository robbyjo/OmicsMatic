"""Audit direct masks, expansion and assignment against a completed Cellpose package replay."""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import tifffile


def read(path):
    return json.loads(path.read_text())


def raster(path):
    return tifffile.imread(str(path))


def equal(first, second):
    a, b = raster(first), raster(second)
    if not np.array_equal(a, b):
        raise ValueError(f"Mask disagreement between {first} and {second}")
    return a


def exact_scores(path, labels):
    n = int(np.count_nonzero(np.unique(labels)))
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [float(r["iou_threshold"]) for r in rows] == [0.5, 0.75, 0.9]
    assert n > 0
    for row in rows:
        assert n == int(row["tp"]) == int(row["reference_objects"]) == int(row["predicted_objects"])
        assert int(row["fp"]) == int(row["fn"]) == 0 and float(row["average_precision"]) == 1
    return dict(objects=n, foreground=int(np.count_nonzero(labels)), pixels=int(labels.size), label_differences=0)


def skeletal(stage, direct):
    from r021_aggregate import aggregate

    cases = read(stage / "package-results.json")
    assert len(cases) == 24 and len(list((stage / "fields").iterdir())) == 8
    scores = {}
    for key, item in cases.items():
        model, field = key.split("/")
        run = stage / "package" / key
        reference = read(direct / model / "scores.json")
        for mode, path in [("raw", "segment/masks.tif"), ("expanded10", "expand/expanded.tif")]:
            equal(run / path, direct / key / (mode + ".tif"))
            expected = reference[field + "-" + mode]
            if item["scores"][mode] != expected:
                raise ValueError(f"Score mismatch for {key} {mode}")
            scores[key + "/" + mode] = expected
        assert item["source_mask_differences"] == 0 and item["skimage_expansion_pixel_differences"] == 0
    return dict(inferences=len(cases), expansion_checks=len(cases), score_rows=2 * len(scores),
                label_differences=0, expansion_differences=0, full_fields=aggregate(scores))


def region(stage, direct):
    from cellpose.metrics import average_precision
    labels, counts = [], {}
    for d in ("17", "30"):
        mask = equal(stage / ("package-" + d) / "masks.tif", direct / ("direct-" + d) / "masks.tif")
        labels.append(mask)
        counts[d] = exact_scores(stage / ("compare-" + d) / "scores.tsv", mask)
    with (stage / "compare-17-30/scores.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    ts = [float(row["iou_threshold"]) for row in rows]
    assert ts == [0.5, 0.75, 0.9]
    ap, tp, fp, fn = average_precision(*labels, threshold=ts)
    for i, row in enumerate(rows):
        assert (tp[i], fp[i], fn[i]) == tuple(int(row[k]) for k in ("tp", "fp", "fn"))
        assert abs(ap[i] - float(row["average_precision"])) < 1e-6
    return dict(diameters=counts, matching_nuclei=dict(zip(map(str, ts), map(int, tp))))


def main():
    if not __debug__:
        raise RuntimeError("Use Python without optimization to retain validation checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("package", "direct8", "direct21", "direct-projection"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--scripts", type=Path, default=Path(__file__).resolve().parents[1] / "cellpose")
    args = parser.parse_args()
    sys.path.insert(0, str(args.scripts.resolve()))
    base = args.package
    bbbc = read(base / "bbbc/results.json")
    assert len(bbbc["controls"]) == 7 and len(bbbc["expansions"]) == 14 and len(bbbc["warnings"]) == 4
    assert all(x["label_differences"] == 0 for x in bbbc["controls"])
    assert all(x["pixel_disagreements"] == 0 for x in bbbc["expansions"])
    jar = bbbc.pop("jar_sha256")
    assert jar == read(base / "r008/package-done.json")["jar_sha256"]
    result = {"jar_sha256": jar, "BBBC039": bbbc,
              "R008_related_control": region(base / "r008", args.direct8),
              "R021": skeletal(base / "r021", args.direct21)}
    mask = equal(base / "projection/masks.tif", args.direct_projection)
    result["R046_method_control_on_UQ"] = exact_scores(base / "projection-scores/scores.tsv", mask)
    (base / "audit.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
