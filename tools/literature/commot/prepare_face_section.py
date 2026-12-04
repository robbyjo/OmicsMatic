"""Restore the published Stereo-seq bin positions in the authors' public C01939A4 AnnData."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

import h5py
import numpy as np

SOURCE_URL = ("https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/"
              "2026_Erickson_Gerstein_Galimullina/StereoSeq/C01939A4.h5ad")
SOURCE_SHA256 = "021c2497955e7ce706e90f4c5c5e04f351c1a7ba987b528160a48b9ea768328f"
READER_SOURCE = ("https://github.com/STOmics/Stereopy/blob/"
                 "3985f46d8a0411af76612b3a2519a8a530243b43/stereo/io/reader.py#L1473")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prepare(source, destination):
    require(sha256(source) == SOURCE_SHA256, "The input differs from the pinned C01939A4 deposit")
    with h5py.File(source, "r") as original:
        require("spatial" not in original["obsm"], "Unexpected deposited spatial coordinate matrix")
        expression = original["X"]
        shape = tuple(expression.attrs["shape"])
        require(shape == (41442, 25417), "Unexpected expression dimensions")
        stored_ids = original["obs/_index"][:]
        packed = np.asarray(stored_ids, dtype=np.uint64)
        require(len(np.unique(packed)) == shape[0] and all(str(int(k)).encode() == s for k, s in zip(packed, stored_ids)),
                "Unexpected or repeated bin identifiers")
        positions = np.column_stack((packed >> np.uint64(32), packed & np.uint64(0xffffffff))).astype(np.uint32)
        require(np.all(positions % 50 == 0) and len(np.unique(positions, axis=0)) == shape[0],
                "Decoded positions do not form distinct coordinates on the study's size-50 grid")
        ptr = expression["indptr"][:]
        require(np.all(np.diff(ptr) > 0), "A published spot has an empty expression row")
        minimum, maximum = float("inf"), 0
        for first in range(0, shape[0], 1024):
            chunk = ptr[first:min(first+1024, shape[0])+1]
            values = expression["data"][chunk[0]:chunk[-1]]
            require(np.isfinite(values).all() and np.min(values) >= 0, "Invalid log-normalized expression")
            totals = np.add.reduceat(np.expm1(values), chunk[:-1]-chunk[0])
            require(np.allclose(totals, 10000.0, atol=1e-6, rtol=0), "Unexpected expression normalization")
            minimum, maximum = min(minimum, float(min(totals))), max(maximum, float(max(totals)))
    destination.mkdir(parents=True, exist_ok=False)
    output = destination / "C01939A4-spatial.h5ad"
    shutil.copyfile(source, output)
    with h5py.File(output, "r+") as restored:
        spatial = restored["obsm"].create_dataset("spatial", data=positions)
        spatial.attrs["encoding-type"] = "array"
        spatial.attrs["encoding-version"] = "0.2.0"
    report = dict(source=SOURCE_URL, source_sha256=SOURCE_SHA256, reader_source=READER_SOURCE,
                  output=output.name, output_sha256=sha256(output), spots=shape[0].item(), genes=shape[1].item(),
                  x_range=[int(positions[:, 0].min()), int(positions[:, 0].max())],
                  y_range=[int(positions[:, 1].min()), int(positions[:, 1].max())], bin_size=50,
                  inverse_log1p_library_sum_range=[minimum, maximum], coordinate_key="spatial")
    (destination / "section.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.source, args.out)
