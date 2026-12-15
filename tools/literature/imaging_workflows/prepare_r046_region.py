#!/usr/bin/env python3
"""Extract seven full-resolution planes from the R046 PanGIAtlas gut slide and independently check their pixels."""
import argparse
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree
import numpy as np
import tifffile

SOURCE = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/139/S-BIAD1139/Files/RE_IBD_20221220_B18-150-1_B17-31592-1_B18-150-1_B17-31592-1_Scan1.ome.tiff"


def decode_region(fh, page, x, y, width, height):
    template = page.keyframe
    tw = template.tilewidth or template.imagewidth
    th = template.tilelength or template.rowsperstrip
    nx = (template.imagewidth + tw - 1) // tw
    result = np.zeros((height, width), dtype=template.dtype)
    for yi in range(y // th, (y + height - 1) // th + 1):
        for xi in range(x // tw, (x + width - 1) // tw + 1):
            n = yi*nx + xi
            count, offset = page.databytecounts[n], page.dataoffsets[n]
            if not count or not offset:
                continue
            fh.seek(offset)
            decoded, position, shape = template.decode(fh.read(count), n, jpegtables=template.jpegtables)
            y0, x0 = position[2:4]
            if (y0, x0) != (yi*th, xi*tw):
                raise ValueError("Unexpected TIFF segment coordinates")
            a, b = max(y, y0), max(x, x0)
            c, d = min(y + height, y0 + shape[1]), min(x + width, x0 + shape[2])
            result[a-y:c-y, b-x:d-x] = decoded[0, a-y0:c-y0, b-x0:d-x0, 0]
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True, help="Unchanged original public study slide")
    p.add_argument("--out", type=Path, required=True, help="New directory")
    p.add_argument("--x", type=int, default=12288)
    p.add_argument("--y", type=int, default=12288)
    p.add_argument("--width", type=int, default=2048)
    p.add_argument("--height", type=int, default=2048)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    digest = hashlib.sha256()
    with a.input.open("rb") as stream:
        while block := stream.read(8388608):
            digest.update(block)
    with tifffile.TiffFile(a.input) as f:
        lev = f.series[0].levels[0]
        if lev.axes != "CYX" or lev.shape[0] != 7 or min(a.x, a.y) < 0 or min(a.width, a.height) < 1:
            raise ValueError("Expected the seven-channel study acquisition and a positive region")
        if a.x + a.width > lev.shape[2] or a.y + a.height > lev.shape[1]:
            raise ValueError("Requested region exceeds the released image")
        pixels = ElementTree.fromstring(f.ome_metadata).find(".//{*}Pixels")
        channels = [dict(ch.attrib) for ch in pixels.findall("{*}Channel")]
        region = np.empty((7, a.height, a.width), dtype=lev.dtype)
        with a.input.open("rb") as fh:
            for index, page in enumerate(lev.pages):
                region[index] = decode_region(fh, page, a.x, a.y, a.width, a.height)
                whole = page.asarray()
                if not np.array_equal(whole[a.y:a.y+a.height, a.x:a.x+a.width], region[index]):
                    raise ValueError(f"Independent whole-plane decode disagrees for channel {index}")
                del whole
        calibration = {k:pixels.attrib[k] for k in ("PhysicalSizeX", "PhysicalSizeY", "PhysicalSizeXUnit", "PhysicalSizeYUnit")}
        names = [ch["Name"] for ch in channels]
        met = dict(calibration, axes="CYX", Channel={"Name":names, "Color":[int(ch["Color"]) for ch in channels]})
        destination = a.out / "r046-region.ome.tif"
        tifffile.imwrite(destination, region, ome=True, metadata=met, photometric="minisblack", compression="zlib")
        with tifffile.TiffFile(destination) as check:
            if not np.array_equal(check.asarray(), region):
                raise ValueError("Region pixels changed during OME-TIFF export")
        summary = {"source":SOURCE, "source_sha256":digest.hexdigest(), "source_bytes":a.input.stat().st_size,
                   "image_shape_cyx":list(lev.shape), "origin_xy":[a.x,a.y], "shape_cyx":list(region.shape),
                   "dtype":str(region.dtype), "source_channels":names, "calibration":calibration,
                   "image_series": [series.name for series in f.series], "all_pixels_independently_decoded":True,
                   "channel_sha256":[hashlib.sha256(np.ascontiguousarray(plane).tobytes()).hexdigest() for plane in region]}
    (a.out / "region.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n",encoding="utf-8")
    print(a.out / "region.json")


if __name__ == "__main__":
    main()
