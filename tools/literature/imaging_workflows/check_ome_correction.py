#!/usr/bin/env python3
"""Compare R046 pyramid output with an independent transcription of the active PanGIAtlas notebook cells."""
import argparse
import csv
import gc
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree

import cv2
import numpy as np
from pyometiff import OMETIFFReader
import tifffile

NAMES = ["DAPI", "Opal 570", "Opal 690", "Opal 480", "Opal 620", "Opal 520", "Sample AF"]
COLORS = [65535, -65281, -16776961, 16777215, -8388353, 16711935, 255]


def make_fixture(file, names=NAMES):
    y, x = np.indices((517, 531))
    a = np.stack([((x*17 + y*19 + k*131 + (x ^ y)*k) % (1600 + 101*k)).astype(np.uint16) for k in range(7)])
    a[:, 2, 0] = [0, 1, 65535, 50000, 1234, 5, 0]
    with tifffile.TiffWriter(file, ome=True) as fixture:
        fixture.write(a, photometric="minisblack", metadata={"axes": "CYX",
        "PhysicalSizeX": 0.4983437248734626, "PhysicalSizeXUnit": "µm",
        "PhysicalSizeY": 0.4983437248734626, "PhysicalSizeYUnit": "µm", "Channel": {"Name": names, "Color": COLORS}})
        fixture.write(a[0, ::20, ::20], photometric="minisblack", metadata={"axes":"YX", "Name":"thumbnail"})


def original(source, file, sublevels):
    image, metadata, _ = OMETIFFReader(fpath=str(source)).read()
    background = cv2.blur(image[6, :, :], (3, 3))
    factors = [1.5, 0.5, 1, 0.25, 0.25, 0.25]
    diagnostics = []
    for k in range(6):
        before = image[k].copy()
        image[k, :, :] = image[k, :, :] - np.minimum(factors[k] * background, image[k, :, :])
        diagnostics.append({"channel": k, "changed": int(np.count_nonzero(before != image[k])),
                            "positive_to_zero": int(np.count_nonzero((before > 0) & (image[k] == 0)))})
    mx = np.max(image[[1, 3, 4, 5], :, :], axis=0)
    image = np.append(image, mx[None, :, :], axis=0)
    metadata["SizeC"] += 1
    metadata["Channels"]["Max project"] = {"Name": "T cell max project", "ID": "Channel:0:7",
                                             "SamplesPerPixel": 1, "Color": "255"}
    subset = {k: metadata[k] for k in ("Channels", "SizeC", "PhysicalSizeX", "PhysicalSizeXUnit",
                                          "PhysicalSizeY", "PhysicalSizeYUnit")}
    height, width = image.shape[1:]
    image = image.transpose((1, 2, 0))
    with tifffile.TiffWriter(file, bigtiff=True, ome=True) as writer:
        for level in range(sublevels + 1):
            writer.write(image.transpose(2, 0, 1), software="Glencoe/Faas pyramid", metadata=subset,
                         resolution=[10000 / metadata["PhysicalSizeX"] / 2**level,
                                     10000 / metadata["PhysicalSizeY"] / 2**level, "CENTIMETER"],
                         compression="zlib", subifds=sublevels if level == 0 else None, subfiletype=1 if level else 0)
            width //= 2
            height //= 2
            if level < sublevels:
                image = cv2.resize(image, dsize=(width, height), interpolation=cv2.INTER_LINEAR)
    return diagnostics


def compare(expected, produced, mode, sublevels):
    levels = []
    with tifffile.TiffFile(expected) as a, tifffile.TiffFile(produced / "corrected.ome.tif") as b:
        assert a.is_bigtiff and b.is_bigtiff and a.is_ome and b.is_ome
        assert len(a.series[0].levels) == len(b.series[0].levels) == sublevels + 1
        for l1, l2 in zip(a.series[0].levels, b.series[0].levels):
            assert l1.axes == l2.axes == "CYX" and l1.shape == l2.shape and l1.dtype == l2.dtype
            assert len(l1.pages) == len(l2.pages) == 8
            for p1, p2 in zip(l1.pages, l2.pages):
                for tag in ("Compression", "ResolutionUnit", "XResolution", "YResolution", "PhotometricInterpretation"):
                    assert p1.keyframe.tags[tag].value == p2.keyframe.tags[tag].value, tag
                assert np.array_equal(p1.asarray(), p2.asarray())
            levels.append({"shape_cyx":list(l1.shape), "equal_channel_planes":len(l1.pages)})
        xa = ElementTree.fromstring(a.ome_metadata).find(".//{*}Pixels")
        xb = ElementTree.fromstring(b.ome_metadata).find(".//{*}Pixels")
        for field in ("Type", "SizeC", "SizeX", "SizeY", "PhysicalSizeX", "PhysicalSizeY", "PhysicalSizeXUnit", "PhysicalSizeYUnit"):
            assert xa.get(field) == xb.get(field), field
        got = [ch.get("Name") for ch in xb.findall("{*}Channel")]
        if mode == "published":
            assert got == [ch.get("Name") for ch in xa.findall("{*}Channel")]
        else:
            assert got == NAMES + ["T cell max project"]
    with (produced / "channels.tsv").open(encoding="utf-8") as stream:
        channels = list(csv.DictReader(stream, delimiter="\t"))
    assert [r["source_or_derived_name"] for r in channels] == NAMES + ["T cell max project"]
    return {"mode":mode, "levels":levels, "equal_values":sum(int(np.prod(l["shape_cyx"])) for l in levels),
            "output_names":got, "physical_calibration_and_resolution_tags_equal":True}


def check_errors(args, dest):
    base = dest / "operational"
    base.mkdir()
    image = base / "small.ome.tif"
    wrong = base / "wrong-order.ome.tif"
    for path, names in ((image,NAMES), (wrong,NAMES[::-1])):
        tifffile.imwrite(path, np.zeros((7, 24, 25), np.uint8), ome=True, photometric="minisblack",
                         metadata={"axes":"CYX","Channel":{"Name":names},"PhysicalSizeX":0.5,
                                   "PhysicalSizeXUnit":"µm","PhysicalSizeY":0.5,"PhysicalSizeYUnit":"µm"})
    wrong_axes = base / "wrong-axes.ome.tif"
    tifffile.imwrite(wrong_axes,np.zeros((7,24,25),np.uint8),ome=True,photometric="minisblack",metadata={"axes":"ZYX"})
    broken = base / "malformed.ome.tif"
    broken.write_bytes(b"not a TIFF image")
    cases = [("missing-input",base/"absent.tif",sys.executable,0,3),
             ("missing-interpreter",image,base/"absent-python",0,3),
             ("wrong-order",wrong,sys.executable,0,2),("wrong-primary-axes",wrong_axes,sys.executable,0,2),
             ("malformed",broken,sys.executable,0,2),
             ("too-many-sublevels",image,sys.executable,8,2)]
    if args.missing_package_python:
        cases.append(("missing-packages",image,args.missing_package_python,0,3))
    status = {}
    for label, source, python, sublevels, expected in cases:
        out = base / label
        command = ["java","-jar",str(args.jar.resolve()),"ome-correction","r046","--input",str(source),
                   "--python",str(python),"--sublevels",str(sublevels),"--out",str(out),"--no-config","--no-log"]
        test = subprocess.run(command,capture_output=True,text=True)
        report = json.loads((out/"analysis-status.json").read_text())
        if test.returncode != expected or report["exit_code"] != expected:
            raise ValueError(f"{label} did not return the expected status. {test.stderr}")
        if not (out/"WARNINGS.md").read_text().strip() or (out/"corrected.ome.tif").exists() or (out/"summary.json").exists():
            raise ValueError(f"{label} did not leave an actionable warning and exclude incomplete output")
        status[label] = report["exit_code"]
    return status


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, help="Measured seven-channel OME-TIFF or omit to generate a numerical control")
    p.add_argument("--jar", type=Path, help="OmicsMatic JAR")
    p.add_argument("--worker", type=Path, help="Test the bundled Python worker directly during development")
    p.add_argument("--sublevels", type=int, default=5)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--check-errors", action="store_true", help="Also verify actionable failure and skip output through the JAR")
    p.add_argument("--missing-package-python", help="Optional Python with the three image libraries absent, for a SKIP3 check")
    args = p.parse_args()
    if (args.jar is None) == (args.worker is None):
        p.error("Supply one --jar or --worker")
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=False)
    source = args.input.resolve() if args.input else dest / "control.ome.tif"
    if not args.input:
        make_fixture(source)
    ref = dest / "direct.ome.tif"
    result = {"channel_changes": original(source, ref, args.sublevels)}
    for mode in ("published", "named"):
        target = dest / mode
        if args.jar:
            cmd = ["java", "-jar", str(args.jar.resolve()), "ome-correction", "r046", "--input", str(source),
                   "--python", sys.executable, "--sublevels", str(args.sublevels), "--channel-metadata", mode,
                   "--out", str(target), "--no-config", "--no-log"]
        else:
            target.mkdir()
            cmd = [sys.executable, "-B", str(args.worker.resolve()), str(source), str(target), str(args.sublevels), mode]
        subprocess.run(cmd, check=True)
        result[mode] = compare(ref, target, mode, args.sublevels)
    if args.check_errors:
        if not args.jar:
            p.error("--check-errors requires --jar")
        result["operational"] = check_errors(args, dest)
    result["versions"] = json.loads((dest / "published/summary.json").read_text())["versions"]
    (dest / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
