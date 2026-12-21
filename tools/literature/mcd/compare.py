#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare imc-prepare with readimc and paired Bodenmiller ImcTestData exports."""

import argparse
import csv
import hashlib
from importlib.metadata import version
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

RAW = "210308_ImcTestData_raw.tar.gz"
OME = "210308_ImcTestData_analysis_ometiff.tar.gz"
PREFIX = "datasets/210308_ImcTestData/"
VERSIONS = {"readimc": "0.9.2", "numpy": "2.3.5", "tifffile": "2025.6.11"}
# Deliberately different, overlapping selections. The written panel uses reverse mass order.
PANEL = {"full": ["Pr141", "Sm147", "Eu153", "Yb172"], "ilastik": ["Ag107", "Pr141", "Sm147"]}
TXT_LIMIT = 0.00051
COUNTS = ("raw_values", "hot_pixels", "full_values", "ilastik_values", "training_values", "crop_values")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def archive(path, pin):
    require(path.stat().st_size == pin["bytes"], f"Wrong size for {path.name}. Restore {pin['url']}.")
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == pin["sha256"],
            f"Wrong SHA-256 for {path.name}. Restore {pin['url']}.")
    # Both pinned .tar.gz files are uncompressed tar. Never extract archive paths to disk.
    return tarfile.open(fileobj=io.BytesIO(data), mode="r:")


def member(archive, name):
    item = archive.getmember(PREFIX + name)
    require(item.isfile(), f"Expected a regular file for {name}")
    with archive.extractfile(item) as stream:
        return stream.read()


def table(path, delimiter="\t"):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter=delimiter))


def invoke(args, work, operation, source, *options):
    dest = work / operation
    command = [args.java, "-jar", args.jar, "imc-prepare", operation, "--input", source,
               "--out", dest, *options, "--no-log", "--no-config"]
    proc = subprocess.run(command, cwd=work, capture_output=True, text=True, errors="replace", timeout=120)
    require(proc.returncode == 0, f"{operation} exited {proc.returncode}. {proc.stderr[-1200:]}")
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["status"] in ("completed", "completed-with-warnings") and status["exit_code"] == 0,
            f"{operation} did not complete")
    return dest


def channels(acq):
    return list(zip(acq.channel_names, acq.channel_labels, strict=True))


def inventory(dest, acquisitions):
    rows = table(dest / "acquisitions.tsv")
    header = ("acquisition_id slide_id roi_id width height channels pitch_x pitch_y "
              "start_offset end_offset").split()
    require(rows[0] == header and len(rows) == 1 + len(acquisitions), "Acquisition count or header changed")
    by_id = {int(row[0]): row for row in rows[1:]}
    labels = [["acquisition_id", "page", "metal_tag", "label"]]
    for acq in acquisitions:
        m = acq.metadata
        expected = (acq.id, acq.slide.id, int(m["AcquisitionROIID"]), acq.width_px, acq.height_px,
                    acq.num_channels, acq.pixel_size_x_um, acq.pixel_size_y_um,
                    int(m["DataStartOffset"]), int(m["DataEndOffset"]))
        require(tuple(map(float, by_id[acq.id])) == expected, f"Metadata mismatch at acquisition {acq.id}")
        require(acq.pixel_size_x_um == acq.pixel_size_y_um == 1, "Check the reference pixel size")
        labels.extend([str(acq.id), str(i), tag, label] for i, (tag, label) in enumerate(channels(acq), 1))
    require(table(dest / "channels.tsv") == labels, "Channel inventory differs from readimc")


def equal(actual, expected, name):
    require(actual.dtype == expected.dtype and actual.shape == expected.shape,
            f"{name} has {actual.shape} {actual.dtype}, expected {expected.shape} {expected.dtype}")
    require(actual.tobytes() == expected.tobytes(), f"{name} pixel mismatch")


def ome_image(source, raw, acq, calibrated=False):
    label = source.name if isinstance(source, Path) else "published OME-TIFF"
    with tifffile.TiffFile(source) as tif:
        require(tif.is_ome and tif.series[0].axes == "CYX", f"{label} expected OME channels, y, x")
        equal(tif.asarray(), raw, label)
        pixels = ET.fromstring(tif.ome_metadata).find("./{*}Image/{*}Pixels")
    require(pixels is not None and pixels.get("DimensionOrder") == "XYCZT" and pixels.get("Type") == "float"
            and [int(pixels.get("Size" + axis)) for axis in "CYXZT"] == [*raw.shape, 1, 1],
            f"{label} dimensions or pixel type")
    labels = [(node.get("Fluor"), node.get("Name")) for node in pixels.findall("{*}Channel")]
    require(labels == channels(acq), f"{label} channel tags or labels")
    for axis in "XY":
        size = pixels.get("PhysicalSize" + axis)
        require((size is not None and float(size) == 1) if calibrated else size is None,
                f"{label} incorrect physical size along {axis}")


def text_error(data, raw, acq):
    header = data.splitlines()[0].decode("utf-8-sig").split("\t")
    require(header == "Start_push End_push Pushes_duration X Y Z".split()
            + [f"{label}({tag}Di)" for tag, label in channels(acq)], "TXT labels differ from readimc")
    rows = np.loadtxt(io.BytesIO(data), delimiter="\t", skiprows=1)
    height, width = raw.shape[1:]
    y, x = np.indices((height, width))
    require(rows.shape == (height * width, len(header)) and np.array_equal(rows[:, 3], x.ravel())
            and np.array_equal(rows[:, 4], y.ravel()), "TXT coordinate mismatch")
    error = float(np.max(np.abs(rows[:, 6:].T.reshape(raw.shape) - raw)))
    require(error <= TXT_LIMIT, f"TXT absolute error {error} exceeds {TXT_LIMIT}")
    return error


def filtered(raw):
    # The center is excluded from the reflected 3x3 neighborhood.
    padded = np.pad(raw, ((0, 0), (1, 1), (1, 1)), mode="reflect")
    windows = np.lib.stride_tricks.sliding_window_view(padded, (3, 3), axis=(1, 2))
    neighbors = np.delete(windows.reshape(*raw.shape, 9), 4, axis=-1).max(axis=-1)
    hot = raw - neighbors > np.float32(50)
    values = np.where(hot, neighbors, raw)
    require(values.min() >= 0 and values.max() < 65536, "Filtered pixels would overflow uint16")
    stack = values.astype(np.uint16)
    return stack, hot.sum(axis=(1, 2)), (stack != values).sum(axis=(1, 2))


def training(stack):
    average = np.minimum(stack.mean(axis=0) * 100, 65535).astype(np.float32)
    image = np.concatenate((average[None], stack)).astype(np.float64)
    # Separable linear interpolation on pixel centers with replicated edge samples.
    for axis in (1, 2):
        size = image.shape[axis]
        grid = (np.arange(2 * size) + 0.5) / 2 - 0.5
        left = np.floor(grid).astype(int)
        weight = (grid - left).reshape((-1, 1) if axis == 1 else (1, -1))
        image = (np.take(image, left, axis=axis, mode="clip") * (1 - weight)
                 + np.take(image, left + 1, axis=axis, mode="clip") * weight)
    return np.rint(image.astype(np.float32)).astype(np.uint16)


def check_stack(path, expected, pixel):
    with tifffile.TiffFile(path) as tif:
        equal(tif.asarray(), expected, path.name)
        im = tif.imagej_metadata
        require(im and im["channels"] == len(expected) and im["unit"] == "um"
                and im["pixel_width"] == im["pixel_height"] == pixel, f"{path.name} channel or scale mismatch")

def check_processing(dest, raw, acq):
    stack, hot, fractional = filtered(raw)
    counts = {"raw_values": raw.size, "hot_pixels": int(hot.sum())}
    audit = ["acquisition_page metal_tag label full_page ilastik_page hot_pixels fractional_pixels".split()]
    for index, (tag, label) in enumerate(channels(acq)):
        pages = [tags.index(tag) + 1 if tag in tags else 0 for tags in PANEL.values()]
        require(any(pages), f"Missing reference panel channel {tag}")
        audit.append(list(map(str, (index + 1, tag, label, *pages, hot[index], fractional[index]))))
    require(table(dest / "channel-audit.tsv") == audit, "Channel pages, hot or fractional pixel counts differ")
    for name, tags in PANEL.items():
        path = dest / f"acquisition_{name}"
        require(path.with_suffix(".csv").read_text(encoding="utf-8").splitlines() == tags,
                f"Unexpected {name} channel order")
        selected = stack[[acq.channel_names.index(tag) for tag in tags]]
        check_stack(path.with_suffix(".tiff"), selected, 1)
        counts[name + "_values"] = selected.size
    scaled = training(stack[[acq.channel_names.index(tag) for tag in PANEL["ilastik"]]])
    crop = scaled[:, 3:23, 2:22]
    check_stack(dest / "acquisition_ilastik_s2.tiff", scaled, 0.5)
    check_stack(dest / "crop.tiff", crop, 0.5)
    require(table(dest / "crop.tsv") == ["x y width height pixel_um width_um height_um seed".split(),
                                         "2 3 20 20 0.5 10.0 10.0 NA".split()], "Incorrect crop location or scale")
    return dict(counts, training_values=scaled.size, crop_values=crop.size)


def check_roi(args, work, source, panel, reader, acq, raw_tar, ome_tar):
    raw = reader.read_acquisition(acq)
    stem = source.stem
    require(raw.dtype == np.float32 and raw.shape == (acq.num_channels, acq.height_px, acq.width_px),
            "readimc returned an unexpected pixel layout")
    text = member(raw_tar, f"raw/{stem}/{stem}_{acq.description}_{acq.id}.txt")
    error = text_error(text, raw, acq)
    original = member(ome_tar, f"analysis/ometiff/{stem}/{stem}_s{acq.slide.id}_a{acq.id}_ac.ome.tiff")
    ome_image(io.BytesIO(original), raw, acq)
    target = ("--acquisition", str(acq.id))
    export = invoke(args, work, "export", source, *target)
    convert = invoke(args, work, "convert", source, *target, "--panel", panel,
                     "--crop-size", "20", "--crop-at", "2,3", "--pixel-um", "1")
    expected = [["channel_name", "channel_label"], *map(list, channels(acq))]
    for dest in (export, convert):
        require(table(dest / "acquisition.csv", ",") == expected, f"{dest.name} channel list")
        ome_image(dest / "acquisition.ome.tiff", raw, acq, calibrated=dest == convert)
    return {"container": source.name, "acquisition_id": acq.id, "shape_cyx": list(raw.shape),
            "max_txt_abs_error": error, **check_processing(convert, raw, acq)}


def verify(args):
    pins = json.loads(Path(__file__).with_name("pins.json").read_text(encoding="utf-8-sig"))
    jar_hash = sha256(args.jar)
    reports = []
    with archive(args.refs / RAW, pins[RAW]) as raw_tar, archive(args.refs / OME, pins[OME]) as ome_tar, \
            TemporaryDirectory(dir=args.out.parent, prefix="imc-") as tmp:
        root = Path(tmp).resolve()
        panel = root / "panel.csv"
        with panel.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["Metal Tag", "full", "ilastik"])
            for tag in ("Yb172", "Eu153", "Sm147", "Pr141", "Ag107"):
                writer.writerow([tag, *(int(tag in tags) for tags in PANEL.values())])

        for i in range(1, 6):
            stem = f"20210305_NE_mockData{i}"
            with TemporaryDirectory(dir=root) as directory:
                work = Path(directory)
                source = work / (stem + ".mcd")
                source.write_bytes(member(raw_tar, f"raw/{stem}/{source.name}"))
                with readimc.MCDFile(source) as reader:
                    acquisitions = [a for slide in reader.slides for a in slide.acquisitions]
                    require(len(acquisitions) == 3 and {a.id for a in acquisitions} == {1, 2, 3},
                            f"{stem} requires all three acquisitions")
                    inventory(invoke(args, work, "list", source), acquisitions)
                    for acq in acquisitions:
                        with TemporaryDirectory(dir=work) as roi:
                            try:
                                reports.append(check_roi(args, Path(roi), source, panel, reader, acq, raw_tar, ome_tar))
                            except Exception as exc:
                                raise ValueError(f"{stem} acquisition {acq.id}. {exc}") from exc
    require(sha256(args.jar) == jar_hash, "The supplied JAR changed during validation")
    return {"status": "PASS", "containers": len({r["container"] for r in reports}),
            "acquisitions": len(reports), **{key: sum(r[key] for r in reports) for key in COUNTS},
            "max_txt_abs_error": max(r["max_txt_abs_error"] for r in reports), "txt_tolerance": TXT_LIMIT,
            "versions": VERSIONS, "archives": {k: pins[k] for k in (RAW, OME)}, "jar_sha256": jar_hash,
            "panel": PANEL, "rois": reports, "warnings": [
                "Public ImcTestData and a validation panel only. No P040 acquisition or segmentation was run."
            ]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True, help="Directory with both pinned reference archives")
    parser.add_argument("--jar", type=Path, required=True, help="Packaged OmicsMatic JAR")
    parser.add_argument("--java", required=True, help="Java executable path or command")
    parser.add_argument("--out", type=Path, required=True, help="New comparison JSON file")
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink() or not args.out.parent.is_dir():
        parser.exit(2, "FAIL2. Supply a new --out file in an existing writable directory.\n")
    java = shutil.which(args.java)
    if not java or not args.jar.is_file():
        parser.exit(3, "SKIP3. Set --java to an installed Java executable and --jar to a readable package.\n")
    args.java = Path(java).resolve()
    args.jar = args.jar.resolve()
    for filename in (RAW, OME):
        if not (args.refs / filename).is_file():
            parser.exit(3, f"SKIP3. Restore {filename} from pins.json under --refs and retry.\n")
    try:
        global np, tifffile, readimc
        import numpy as np
        import readimc
        import tifffile
        actual = {name: version(name) for name in VERSIONS}
        if actual != VERSIONS:
            raise ImportError(f"Found {actual}")
    except ImportError as exc:
        required = " ".join(f"{key}=={val}" for key, val in VERSIONS.items())
        parser.exit(3, f"SKIP3. Use a verification environment with {required}. {exc}\n")
    try:
        report = verify(args)
        payload = json.dumps(report, allow_nan=False, indent=2)
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            output.write(payload + "\n")
    except (OSError, ValueError, TypeError, IndexError, KeyError, csv.Error, ET.ParseError,
            tarfile.TarError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"FAIL2. Check the pinned references, Java outputs and report destination. {exc}\n")
    for warning in report["warnings"]:
        print("WARNING.", warning, file=sys.stderr)
    print(payload)


if __name__ == "__main__":
    main()
