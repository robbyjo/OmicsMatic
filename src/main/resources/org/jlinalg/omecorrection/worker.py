"""R046 multiplex slide correction using pyometiff, OpenCV and tifffile."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from xml.etree import ElementTree as ET

NAMES = ("DAPI", "Opal 570", "Opal 690", "Opal 480", "Opal 620", "Opal 520", "Sample AF")
FACTORS = (1.5, 0.5, 1.0, 0.25, 0.25, 0.25)
PROJECTION = (1, 3, 4, 5)


def xml_pixels(xml):
    root = ET.fromstring(xml)
    images = root.findall("{*}Image")
    if not images:
        raise ValueError("Missing OME Image metadata for the primary acquisition")
    pixels = images[0].find("{*}Pixels")
    if pixels is None:
        raise ValueError("Missing OME Pixels metadata")
    return pixels


def read_description(xml, metadata, shape):
    pixels = xml_pixels(xml)
    if (int(pixels.get("SizeT", "0")), int(pixels.get("SizeZ", "0"))) != (1, 1):
        raise ValueError("Select a single time point and Z plane before correction")
    channels = [dict(ch.attrib) for ch in pixels.findall("{*}Channel")]
    names = [ch.get("Name", "") for ch in channels]
    if [x.replace(" ", "").casefold() for x in names] != [x.replace(" ", "").casefold() for x in NAMES]:
        raise ValueError("Expected this acquisition order: " + ", ".join(NAMES) + ". Check the names in OME-XML")
    if list(shape) != [7, int(pixels.get("SizeY", "0")), int(pixels.get("SizeX", "0"))]:
        raise ValueError("Expected seven intensity channels in CYX order")
    if int(metadata["SizeC"]) != 7:
        raise ValueError("pyometiff SizeC disagrees with the seven OME channels")
    scale = {}
    for axis in ("X", "Y"):
        key = "PhysicalSize" + axis
        value = float(metadata[key])
        unit = str(metadata[key + "Unit"])
        if not math.isfinite(value) or value <= 0 or unit not in ("µm", "μm", "um"):
            raise ValueError("Supply positive PhysicalSizeX/Y in micrometres for the study resolution rule")
        scale[key] = value
        scale[key + "Unit"] = unit
    for name in names:
        if name not in metadata["Channels"]:
            raise ValueError("pyometiff and OME-XML disagree on the channel name " + name)
    channels.append({"ID": "Channel:0:7", "Name": "T cell max project", "SamplesPerPixel": "1", "Color": "255"})
    return channels, scale


def plane_hash(plane):
    import numpy as np
    return hashlib.sha256(memoryview(np.ascontiguousarray(plane)).cast("B")).hexdigest()


def process(source, dest, sublevels, mode, versions):
    import cv2
    import numpy as np
    from pyometiff import OMETIFFReader
    import tifffile

    with tifffile.TiffFile(source) as handle:
        series_count = len(handle.series)
        if not handle.is_ome or not series_count or handle.series[0].axes != "CYX":
            raise ValueError("Supply an OME-TIFF whose primary series has CYX axes, a single Z plane and a single time point")
        if min(handle.series[0].shape[1:]) < 2 ** sublevels:
            raise ValueError("Too many pyramid sublevels for this image. Reduce --sublevels")
    image, metadata, xml = OMETIFFReader(fpath=str(source)).read()
    if image.dtype not in (np.uint8, np.uint16):
        raise ValueError("Supply unsigned 8-bit or 16-bit intensity pixels")
    channels, scale = read_description(xml, metadata, image.shape)
    height, width = image.shape[1:]
    blur = cv2.blur(image[6], (3, 3))
    for k, factor in enumerate(FACTORS):
        # Assign back to the source integer dtype, as in the notebook. Bound the floating temporaries.
        for begin in range(0, height, 512):
            end = min(height, begin + 512)
            plane = image[k, begin:end]
            plane[:] = plane - np.minimum(factor * blur[begin:end], plane)
    del blur
    projection = image[PROJECTION[0]].copy()
    for k in PROJECTION[1:]:
        np.maximum(projection, image[k], out=projection)
    augmented = np.concatenate((image, projection[None]), axis=0)
    del image, projection
    level_image = augmented.transpose(1, 2, 0)
    del augmented
    annotation = dict(scale, SizeC=8)
    if mode == "published":
        original = metadata["Channels"].copy()
        original["Max project"] = dict(channels[-1], SamplesPerPixel=1)
        annotation["Channels"] = original
    else:
        annotation["Channel"] = {"Name": [c["Name"] for c in channels]}
        if all("Color" in ch for ch in channels):
            annotation["Channel"]["Color"] = [int(ch["Color"]) for ch in channels]
    output = dest / "corrected.ome.tif"
    records = []
    with tifffile.TiffWriter(output, bigtiff=True, ome=True) as writer:
        for level in range(sublevels + 1):
            planes = level_image.transpose(2, 0, 1)
            y, x = planes.shape[1:]
            resolution = [10000 / scale["PhysicalSizeX"] / 2 ** level,
                          10000 / scale["PhysicalSizeY"] / 2 ** level]
            records.append({"level": level, "shape_cyx": list(planes.shape), "resolution_per_cm": resolution,
                            "channel_sha256": [plane_hash(plane) for plane in planes]})
            writer.write(planes, software="Glencoe/Faas pyramid", metadata=annotation,
                         resolution=resolution, resolutionunit="CENTIMETER", photometric="minisblack",
                         compression="zlib", subifds=sublevels if level == 0 else None,
                         subfiletype=1 if level else 0)
            del planes
            if level < sublevels:
                level_image = cv2.resize(level_image, dsize=(x // 2, y // 2), interpolation=cv2.INTER_LINEAR)
    del level_image
    with tifffile.TiffFile(output) as f:
        if not (f.is_ome and f.is_bigtiff and len(f.series) == 1 and len(f.series[0].levels) == len(records)):
            raise ValueError("Failed output OME BigTIFF pyramid readback")
        for record, level in zip(records, f.series[0].levels):
            if level.axes != "CYX" or list(level.shape) != record["shape_cyx"] or len(level.pages) != 8:
                raise ValueError("Output pyramid dimensions differ from the corrected channels")
            for expected, page in zip(record["channel_sha256"], level.pages):
                if plane_hash(page.asarray()) != expected:
                    raise ValueError("Output pyramid pixel values differ on complete TIFF readback")
        pixels = xml_pixels(f.ome_metadata)
        emitted = [node.get("Name") for node in pixels.findall("{*}Channel")]
        if len(emitted) != 8 or (mode == "named" and emitted != [c["Name"] for c in channels]):
            raise ValueError("Output OME channel annotation did not survive TIFF readback")
        for key, value in scale.items():
            if key.endswith("Unit"):
                matches = pixels.get(key) == value
            else:
                matches = math.isclose(float(pixels.get(key, "nan")), value, rel_tol=1e-12)
            if not matches:
                raise ValueError("Output OME physical calibration differs for " + key)
    with (dest / "channels.tsv").open("w", newline="", encoding="utf-8") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(["index", "source_or_derived_name", "source_color", "ome_output_name", "operation"])
        for index, (channel, name) in enumerate(zip(channels, emitted)):
            op = "AF subtraction" if index < 6 else ("original AF" if index == 6 else "maximum of corrected channels 1,3,4,5")
            table.writerow([index, channel["Name"], channel.get("Color", ""), name or "", op])
    warnings = []
    if any(not name for name in emitted):
        warnings.append("The notebook's Channels dictionary produced unnamed OME channels. See channels.tsv, or use --channel-metadata named to write names in OME-XML.")
    summary = {"versions": versions, "input_series_count": series_count, "selected_series": 0,
               "input_shape_cyx": [7, height, width], "physical_calibration": scale,
               "output_dtype": str(level.dtype), "source_channels": [c["Name"] for c in channels[:-1]],
               "ome_output_names": emitted, "channel_metadata": mode, "blur_kernel": [3, 3],
               "correction_factors": list(FACTORS), "projection_channels": list(PROJECTION),
               "levels": records, "complete_pixel_readback": True, "warnings": warnings}
    (dest / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main():
    try:
        import cv2
        import numpy
        import pyometiff
        import imagecodecs
        import tifffile
        from importlib.metadata import version
    except (ImportError, OSError) as error:
        print("Install pyometiff, opencv-python-headless, tifffile, numpy and required codecs in the interpreter selected with --python:", error,
              file=sys.stderr)
        return 3
    try:
        process(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4],
                {"pyometiff": version("pyometiff"), "opencv": cv2.__version__, "tifffile": tifffile.__version__, "numpy": numpy.__version__})
    except ImportError as error:
        print("Install the missing TIFF codec or reader dependency in the interpreter selected with --python:", error, file=sys.stderr)
        return 3
    except Exception as error:
        print(f"{type(error).__name__}: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
