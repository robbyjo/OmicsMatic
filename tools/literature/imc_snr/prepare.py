#!/usr/bin/env python3
"""Export P040 human IMC pixels and segmentation IDs from Zenodo 20038486.

Reads only the two pinned XDR v3 CytoImageList files. Requires NumPy and
tifffile. The full export needs about 27 GiB of free space. Input provenance
and restore commands: docs/literature/p040-spatial/STUDY-REFERENCES.json.
"""
import argparse
import csv
import gzip
import hashlib
import re
import struct
from pathlib import Path

import numpy as np
import tifffile


FIELDS = 352
CHANNELS = 40
IMAGES_SHA256 = "1b7daf2fdab0a87f66690a700054ebfb450649773607a56e5a3252bfa9668a95"
MASKS_SHA256 = "95fba802121b4f53527444769bf26be206fb8ee22887a432a6669f79b73bcff4"
# SHA256 of the two independently checked names(listData) vectors joined
# with LF. This pins the mapping even in a prefix run that stops before
# reaching the image names at the end of the 28 GB decompressed stream.
IDS_SHA256 = "0a0610e65acbafb9268fb196e7e166ab39ea74e24a568c97b085cfd24848cf2d"


def verify(path, expected):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(2**20), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError(f"{path}: SHA256 mismatch. Restore the original Zenodo 20038486 file.")


def words(stream, n):
    return struct.unpack(f">{n}I", stream.read(n * 4))


def expect(stream, *values):
    if words(stream, len(values)) != values:
        raise ValueError(f"Unexpected P040 RDS structure at decompressed byte {stream.tell()}")


def string(stream):
    expect(stream, 0x40009)  # ASCII CHARSXP
    length, = words(stream, 1)
    return stream.read(length).decode("ascii")


def attribute(stream, name, ref, first):
    expect(stream, 0x402)  # tagged pairlist node
    if first:
        expect(stream, 1)
        if string(stream) != name:
            raise ValueError(f"Expected {name} attribute")
    else:
        expect(stream, (ref << 8) | 0xff)  # previously serialized symbol


def start(stream):
    # The digest-pinned S4 version and elementType occupy the first 298 bytes.
    if not stream.read(306).endswith(b"listData"):
        raise ValueError("Missing CytoImageList listData slot")
    expect(stream, 0x213, FIELDS)


def field(stream, first, image):
    # Each EBImage is a column-major R array [x, y, channel]. The contiguous
    # bytes therefore have C order [page, row, column] without transposition.
    expect(stream, 0x1030e if image else 0x1030d)
    count, = words(stream, 1)
    dtype = np.dtype(">f8" if image else ">i4")
    pixels = np.frombuffer(stream.read(count * dtype.itemsize), dtype=dtype, count=count)
    attribute(stream, "dim", 6, first)
    expect(stream, 13, 3 if image else 2)
    width, height = words(stream, 2)
    if image:
        expect(stream, CHANNELS)
    attribute(stream, "colormode", 7, first)
    expect(stream, 13, 1, 0)
    attribute(stream, "class", 2, False)
    expect(stream, 0x210, 1)
    if string(stream) != "Image":
        raise ValueError("Expected Image class")
    attribute(stream, "package", 8, first)
    expect(stream, 16, 1)
    if string(stream) != "EBImage":
        raise ValueError("Expected EBImage package")
    expect(stream, 254)
    if not image:
        expect(stream, 254)
        if pixels.min() < 0 or pixels.max() > 65535:
            raise ValueError("Mask labels cannot be represented as uint16")
        return pixels.reshape(height, width).astype("<u2")

    attribute(stream, "dimnames", 9, first)
    expect(stream, 19, 3, 254, 254, 16, CHANNELS)
    markers = [string(stream) for _ in range(CHANNELS)]
    expect(stream, 254)
    if len(set(markers)) != CHANNELS or not all(markers):
        raise ValueError("Missing or duplicate marker names")
    return pixels.reshape(CHANNELS, height, width).astype("<f8"), markers


def names(stream):
    attribute(stream, "names", 3, False)
    expect(stream, 16, FIELDS)
    ids = [string(stream) for _ in range(FIELDS)]
    expect(stream, 254)
    if len(set(ids)) != FIELDS or not all(re.fullmatch(r"P\d{3}_\d+", roi) for roi in ids):
        raise ValueError("Missing or duplicate ROI names")
    if hashlib.sha256("\n".join(ids).encode("ascii")).hexdigest() != IDS_SHA256:
        raise ValueError("Unexpected ROI order in the pinned study")
    stream.read()  # consume the remaining S4 metadata and verify the gzip trailer
    return ids


def write_tiff(path, pixels):
    tifffile.imwrite(path, pixels, photometric="minisblack", byteorder="<",
                     compression=None, metadata=None, software=False)


def export(images, masks, out, limit):
    verify(images, IMAGES_SHA256)
    verify(masks, MASKS_SHA256)
    out.mkdir(parents=True, exist_ok=False)
    # Names follow all arrays. Store the small masks by position until their
    # identifiers have been decoded, keeping only one field in memory.
    shapes = []
    with gzip.open(masks, "rb") as source:
        start(source)
        for i in range(FIELDS):
            mask = field(source, i == 0, False)
            if i < limit:
                shapes.append(mask.shape)
                write_tiff(out / f"mask-{i+1:03d}.tif", mask)
        ids = names(source)

    rows = []
    panel = None
    with gzip.open(images, "rb") as source:
        start(source)
        for i, roi in enumerate(ids[:limit]):
            pixels, markers = field(source, i == 0, True)
            if pixels.shape[1:] != shapes[i] or (panel is not None and markers != panel):
                raise ValueError(f"{roi}: inconsistent image dimensions or marker order")
            panel = markers
            image = f"{roi}.tif"
            write_tiff(out / image, pixels)
            del pixels
            for page, marker in enumerate(markers, 1):
                rows.append((roi, marker, image, page, f"mask-{i+1:03d}.tif", 1))
            if (i + 1) % 25 == 0:
                print(f"Exported {i + 1}/{limit} fields", flush=True)
        if limit == FIELDS and names(source) != ids:
            raise ValueError("Image IDs and mask IDs differ")

    # Publish the manifest only once all selected fields passed validation.
    with (out / "planes.tsv").open("x", encoding="utf-8", newline="") as manifest:
        writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
        writer.writerow(("image_id", "marker", "image", "page", "mask", "mask_page"))
        writer.writerows(rows)
    print(f"Exported {limit} fields and {len(rows)} marker planes to {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", type=Path, required=True, help="images_spe.rds")
    parser.add_argument("--masks", type=Path, required=True, help="masks_spe.rds")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--limit", type=int, default=FIELDS, help="first N fields in release order")
    args = parser.parse_args()
    if not 1 <= args.limit <= FIELDS:
        parser.error(f"--limit must be between 1 and {FIELDS}")
    if args.out.exists():
        parser.error("--out must name a new directory")
    try:
        export(args.images, args.masks, args.out, args.limit)
    except (OSError, EOFError, ValueError, struct.error) as exc:
        parser.exit(1, f"ERROR: {exc}\nDiscard any partial export and retry with a new directory.\n")


if __name__ == "__main__":
    main()
