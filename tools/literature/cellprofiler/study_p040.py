#!/usr/bin/env python3
"""Reconstruct and check one whole human lymph-node field from the original P040 release."""

import argparse
import hashlib
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import tifffile

ROI = "P001_1"
PREFIX = "P001_s0_a1_ac"
SHAPE = (40, 500, 500)
STAGE3_HASH = "0075ea88ea67a94deead02ad2b7574ac152cca096fc3fb8fcccb08034ee67558"
PIPE_HASH = "819b92c7f8583063dd7e0b538abe8241a79e581a2029aa3c0fec9577173b1150"
TOL = 1e-7


def sha(path):
    result = hashlib.sha256()
    with open(path, "rb") as stream:
        for data in iter(lambda: stream.read(1048576), b""):
            result.update(data)
    return result.hexdigest()


def write_json(path, record):
    Path(path).write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def pipeline(source, destination):
    project = source / "3_measure_mask.cpproj"
    if sha(project) != STAGE3_HASH:
        raise ValueError("Unexpected P040 measurement project")
    with h5py.File(project) as f:
        experiment = f["Measurements/2023-07-17-11-07-28/Experiment"]
        if experiment["CellProfiler_Version/data"][0] != b"4.2.4":
            raise ValueError("Unexpected CellProfiler version")
        bounds = experiment["Pipeline_Pipeline/index"][0]
        if list(bounds) != [0, 1, 2]:
            raise ValueError("Unexpected stored pipeline index")
        data = experiment["Pipeline_Pipeline/data"][int(bounds[1])]
    if hashlib.sha256(data).hexdigest() != PIPE_HASH:
        raise ValueError("Unexpected stored measurement pipeline")
    sections = data.decode().strip().split("\n\n")
    if len(sections) != 16:
        raise ValueError("Expected header and fifteen original modules")
    # Keep the authors' original label, neighborhood, morphology, FullStack
    # intensity, image-summary and export modules. The published RDS collection
    # contains FullStack and cellmask only. The independent probability output
    # and its branch cannot be reconstructed from these two inputs.
    selected = [1, 2, 3, 4, 5, 6, 7, 9, 10, 12]
    result = [sections[0].replace("ModuleCount:15", f"ModuleCount:{len(selected)}")]
    for new_number, number in enumerate(selected, 1):
        block = sections[number]
        if number == 2:
            lines = block.splitlines()
            idx = lines.index("    Metadata extraction method:Import from file")
            block = "\n".join(lines[:idx]).replace("Extraction method count:2", "Extraction method count:1")
        if number == 3:
            lines = block.splitlines()
            start = next(
                i
                for i, line in enumerate(lines)
                if "Select the rule criteria:" in line and "_Probabilities_s1.tiff" in line
            )
            end = next(i for i in range(start + 1, len(lines)) if "Select the rule criteria:" in lines[i])
            block = "\n".join(lines[:start] + lines[end:])
            block = block.replace("Assignments count:3", "Assignments count:2")
            block = block.replace("'ProbabStack': 'acname', ", "").replace("'ProbabStack': 'acid', ", "")
        block = re.sub(r"module_num:\d+", f"module_num:{new_number}", block, count=1)
        result.append(block)
    destination.write_text("\n\n".join(result) + "\n", encoding="utf-8")


def prepare(source, export, out):
    out.mkdir(parents=True, exist_ok=False)
    native, upstream = out / "native-input", out / "upstream-input"
    native.mkdir()
    upstream.mkdir()
    labels = np.fromfile(export / "labels-i32le.bin", dtype="<i4").reshape(SHAPE[1:])
    source_values = np.fromfile(export / "image-f64le.bin", dtype="<f8").reshape(SHAPE)
    markers = (export / "markers.txt").read_text().splitlines()
    expected = pd.read_csv(export / "author-counts.tsv", sep="\t", float_precision="round_trip").set_index(
        "ObjectNumber"
    )
    if markers != list(expected.columns[1:]) or len(markers) != SHAPE[0]:
        raise ValueError("Marker axes differ between source image and assay")
    ids, areas = np.unique(labels, return_counts=True)
    if (
        ids[0] != 0
        or not np.array_equal(ids[1:], expected.index)
        or not np.array_equal(areas[1:], expected.AreaShape_Area)
    ):
        raise ValueError("Released mask and author assay IDs or object areas differ")
    # All ten million stored doubles are exact code/65535, including zeros.
    # Use the documented uint16 encoding and check inversion for every pixel.
    raw = np.rint(source_values * 65535)
    if raw.min() < 0 or raw.max() > 65535 or not np.array_equal(raw / 65535, source_values):
        raise ValueError("Source pixel lattice is not exactly recoverable as uint16")
    original = raw.astype(np.uint16)
    mask = labels.astype(np.uint16)
    measurements = np.column_stack(
        [np.bincount(labels.ravel(), weights=plane.ravel())[1:] / areas[1:] for plane in original]
    )
    errors = np.abs(measurements - expected.loc[:, markers].values)
    if errors.max() > TOL:
        raise ValueError(f"Original author counts and pixel-derived means differ: {errors.max()}")
    manifest = ["image_name\timage\tplane\tdivisor"]
    aliases = []
    for number, (marker, plane) in enumerate(zip(markers, original), 1):
        alias = re.sub(r"[^A-Za-z0-9_]", "_", marker)
        if alias in aliases:
            raise ValueError("Duplicate CLI marker alias")
        aliases.append(alias)
        path = native / f"channel{number:02d}.tif"
        tifffile.imwrite(path, plane, photometric="minisblack", metadata=None)
        if not np.array_equal(plane, tifffile.imread(path)):
            raise ValueError(f"Lossless channel readback failed: {marker}")
        manifest.append(f"{alias}\t{path.name}\t1\t1")
    tifffile.imwrite(native / "labels.tif", mask, photometric="minisblack", metadata=None)
    (native / "channels.tsv").write_text("\n".join(manifest) + "\n")
    # ImageJ channel metadata allows Bio-Formats to open a 40-channel (not z) stack.
    stack = upstream / f"{PREFIX}_full.tiff"
    label_image = upstream / f"{PREFIX}_ilastik_s2_Probabilities_mask.tiff"
    tifffile.imwrite(stack, original, imagej=True, photometric="minisblack", metadata={"axes": "CYX"})
    tifffile.imwrite(label_image, mask, photometric="minisblack", metadata=None)
    if not np.array_equal(tifffile.imread(stack), original) or not np.array_equal(
        tifffile.imread(label_image), mask
    ):
        raise ValueError("Upstream TIFF readback failed")
    pipeline(source, out / "p040-fullstack-measurement.cppipe")
    (out / "files.txt").write_text(f"{stack.resolve()}\n{label_image.resolve()}\n")
    write_json(
        out / "input.json",
        {
            "roi": ROI,
            "dimensions_cyx": list(SHAPE),
            "image_collections": 352,
            "assay_cells_in_release": 870277,
            "objects": len(expected),
            "object_pixels": int(sum(areas[1:])),
            "pixel_roundtrip_exact": True,
            "ion_count_range": [int(original.min()), int(original.max())],
            "matching_object_areas": len(expected),
            "source_means_compared": errors.size,
            "max_abs_error_source_means": float(errors.max()),
            "mean_abs_error_source_means": float(errors.mean()),
            "markers": markers,
            "cli_marker_names": aliases,
            "native_vs_original_scaling": "integer ion counts divided by 1 for Java; original normalized CellProfiler CSV multiplied by 65535, following imcRtools read_cpout.",
            "project_sha256": STAGE3_HASH,
            "original_pipeline_sha256": PIPE_HASH,
            "projected_pipeline_sha256": sha(out / "p040-fullstack-measurement.cppipe"),
            "fullstack_tiff_sha256": sha(stack),
            "labels_tiff_sha256": sha(label_image),
        },
    )
    print(
        f"{len(markers)} channels, {len(expected)} objects, {errors.size} source means, max error {errors.max():g}"
    )


def compare(export, prepared, table, mode, receipt):
    metadata = json.loads((prepared / "input.json").read_text())
    expected = pd.read_csv(export / "author-counts.tsv", sep="\t", float_precision="round_trip").set_index(
        "ObjectNumber"
    )
    actual = pd.read_csv(
        table, sep="\t" if mode == "native" else ",", float_precision="round_trip"
    ).set_index("ObjectNumber")
    if not actual.index.is_unique or not np.array_equal(actual.index, expected.index):
        raise ValueError("Cell identifiers differ from the released object table")
    comparisons = []
    integrated = []
    if mode == "native":
        native_inputs = prepared / "native-input"
        pixels = tifffile.imread(native_inputs / "labels.tif").ravel()
    for i, (marker, alias) in enumerate(zip(metadata["markers"], metadata["cli_marker_names"]), 1):
        if mode == "native":
            column = f"Intensity_MeanIntensity_{alias}"
            plane = tifffile.imread(native_inputs / f"channel{i:02d}.tif")
            sums = np.bincount(pixels, weights=plane.ravel())[1:]
            delta = np.abs(actual[f"Intensity_IntegratedIntensity_{alias}"].values - sums)
            integrated.append(
                {
                    "marker": marker,
                    "pairs": len(delta),
                    "max_abs_error": float(delta.max()),
                    "unequal": int(np.count_nonzero(delta)),
                }
            )
            if not np.array_equal(actual[f"Pixels_{alias}"], expected["AreaShape_Area"]):
                raise ValueError(f"Native object pixel count differs from author area for {marker}")
            scale = 1
        else:
            column = f"Intensity_MeanIntensity_FullStack_c{i}"
            if not np.array_equal(actual["AreaShape_Area"], expected["AreaShape_Area"]):
                raise ValueError("Original CellProfiler object areas differ from author measurements")
            scale = 65535
        observed = actual[column].values * scale
        target = expected[marker].values
        error = np.abs(observed - target)
        if not np.isfinite(error).all():
            raise ValueError("Nonfinite measurement")
        comparisons.append(
            {
                "marker": marker,
                "column": column,
                "multiplier": scale,
                "pair_count": len(error),
                "max_abs_error": float(error.max()),
                "mean_abs_error": float(error.mean()),
                "outside_tolerance": int(np.count_nonzero(error > TOL)),
            }
        )
    outside = sum(r["outside_tolerance"] for r in comparisons)
    record = {
        "status": "PASS" if outside == 0 else "DISCREPANCY",
        "mode": mode,
        "roi": ROI,
        "objects": len(expected),
        "markers": len(comparisons),
        "area_mismatches": 0,
        "pair_count": sum(r["pair_count"] for r in comparisons),
        "outside_tolerance": outside,
        "absolute_tolerance_counts": TOL,
        "max_abs_error": max(r["max_abs_error"] for r in comparisons),
        "input_fullstack_sha256": metadata["fullstack_tiff_sha256"],
        "measurement_table_sha256": sha(table),
        "per_marker": comparisons,
    }
    if integrated:
        record["integrated_intensity_vs_source_pixel_sums"] = {
            "pairs": sum(row["pairs"] for row in integrated),
            "unequal": sum(row["unequal"] for row in integrated),
            "max_abs_error": max(row["max_abs_error"] for row in integrated),
        }
        if record["integrated_intensity_vs_source_pixel_sums"]["unequal"]:
            record["status"] = "DISCREPANCY"
    if mode == "upstream":
        shape = pd.read_csv(export / "author-shape.tsv", sep="\t", float_precision="round_trip").set_index(
            "ObjectNumber"
        )
        if not np.array_equal(shape.index, actual.index):
            raise ValueError("Shape-table identifiers differ")
        record["author_shape_and_neighbors"] = {}
        for field in shape.columns:
            column = field + "_8" if field == "Neighbors_NumberOfNeighbors" else field
            errors = np.abs(shape[field].values - actual[column].values)
            count = int(np.count_nonzero(~np.isfinite(errors) | (errors > TOL)))
            record["author_shape_and_neighbors"][field] = {
                "pair_count": len(errors),
                "outside_tolerance": count,
                "max_abs_error": float(errors.max()),
            }
            if count:
                record["status"] = "DISCREPANCY"
    write_json(receipt, record)
    if record["status"] != "PASS":
        raise ValueError(f"{outside} measurements differ; inspect {receipt}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    prep = sub.add_parser("prepare")
    for k in ("source", "export", "out"):
        prep.add_argument(k, type=Path)
    check = sub.add_parser("compare")
    check.add_argument("mode", choices=["native", "upstream"])
    for k in ("export", "prepared", "table", "receipt"):
        check.add_argument(k, type=Path)
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare(args.source, args.export, args.out)
    else:
        compare(args.export, args.prepared, args.table, args.mode, args.receipt)


if __name__ == "__main__":
    main()
