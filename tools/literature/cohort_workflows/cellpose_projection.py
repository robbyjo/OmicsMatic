"""Prepare a two-channel CODEX sensitivity image from public UQ region 006.

The UQ release lacks TCR gamma-delta. It supplies an independent control for the R046 method.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import tifffile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scripts", type=Path, default=Path(__file__).resolve().parents[1] / "cellpose")
    parser.add_argument("--region", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.scripts.resolve()))
    from r008_image import RangeFile

    metadata = json.loads((args.region / "image-source.json").read_text())
    channels = (args.region / "channelnames.csv").read_text().strip().splitlines()
    if len(channels) != 60 or [channels[i] for i in [4, 7, 30, 51]] != ["DAPI2", "CD4", "CD8", "CD3e"]:
        raise ValueError("Expected the original 60-channel UQ CODEX panel.")
    dapi = tifffile.imread(str(args.region / "region006-DAPI2-center.tif"))
    if hashlib.sha256(dapi.tobytes()).hexdigest() != "7166f6c599c82158651ea6db5dd5b8b58f86404ee42a7b1b229f745e8727fb95":
        raise ValueError("Restore and verify the central DAPI2 crop.")
    url = "https://zenodo.org/api/records/10258578/files/s293_c001_v001_r001_reg006.ome.tiff/content"
    size = 975434050
    if metadata["source"] != url or metadata["source_bytes"] != size:
        raise ValueError("Unexpected UQ source.")
    width, height = 2688, 3024
    frame = width * height * 2
    # The source stores all 60 uncompressed planes contiguously in ImageJ order.
    offset, last, expected = metadata["source_range_0based_inclusive_sha256"][-1]
    if offset != 65030440 or last - offset + 1 != frame or expected != "1f3ccbd7a1116fb61c3bb9b2b7202272da371f3a060b5cec4c6ed379d97664f9":
        raise ValueError("Unexpected DAPI2 plane layout.")
    stream = RangeFile(url, size)
    stream.seek(offset)
    if hashlib.sha256(stream.read(frame)).hexdigest() != expected:
        raise ValueError("Source DAPI2 plane changed.")
    provenance = {}
    checks = {
        7: "7573ce63393baf2a6511b9e2a6e69d7a277b529b156190ac54ca5385faeb0020",
        30: "21491f8a5c062b42c33fe078f9685eef8b4a8912d07948b988d62fbf7cca3351",
        51: "070ec11d1a8328919f5580d54e5ed0c05800dda527d771aa080e9458ffbee418",
    }
    projection = np.zeros_like(dapi)
    for index in [7, 30, 51]:
        start = offset + (index - 4) * frame
        stream.seek(start)
        data = stream.read(frame)
        if hashlib.sha256(data).hexdigest() != checks[index]:
            raise ValueError("Unexpected input pixels for " + channels[index])
        matrix = np.frombuffer(data, "<u2").reshape(height, width)
        projection = np.maximum(projection, matrix[1000:2024, 832:1856])
        provenance[channels[index]] = dict(channel_index0=index, start=start, bytes=frame,
                                           sha256=hashlib.sha256(data).hexdigest())
    args.out.mkdir(parents=True)
    # R is a maximum projection, G is the nuclear counterstain. The third channel is empty.
    field = np.stack([projection, dapi, np.zeros_like(dapi)], axis=-1)
    tifffile.imwrite(str(args.out / "control.tif"), field, photometric="rgb", metadata=None)
    (args.out / "ranges.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    main()
