"""Compare all 1,937 published P055 cluster-score vectors on puck 1 against the atlas viewer."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import tarfile
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
import zipfile

import numpy as np
import numcodecs

from mouse_maps import ARCHIVE_SHA, matrix


ROOT = "https://storage.googleapis.com/bcdportaldata/batch_231112/cell_spatial/s1/cellscores_cshl_240531/puck1/"
X = "cellxbead.zarr/X/"
CORE = ("cellOptions.json", "coords.csv", X + ".zarray")


def fetch(name):
    for attempt in range(4):
        try:
            with urlopen(Request(ROOT + name, headers={"Accept-Encoding": "identity"}), timeout=60) as response:
                raw = response.read()
                generation = response.headers["x-goog-generation"]
                if len(raw) != int(response.headers["Content-Length"]) or not generation.isdecimal():
                    raise IOError("Incomplete public object: " + name)
                return name, raw, dict(generation=generation, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
        except (HTTPError, URLError, TimeoutError) as exc:
            if attempt == 3 or isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                raise
            time.sleep(2 ** attempt)


def capture(path):
    if path.exists():
        raise FileExistsError(path)
    manifest = {}
    with NamedTemporaryFile(dir=path.parent, prefix=path.name + ".", suffix=".part", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        with zipfile.ZipFile(temporary, "w") as out:
            def store(result):
                name, raw, details = result
                out.writestr(zipfile.ZipInfo(name), raw)
                manifest[name] = details
                return raw
            labels = json.loads(store(fetch(CORE[0])))["cellOptions"]
            for name in CORE[1:]:
                store(fetch(name))
            if len(labels) != 1937:
                raise ValueError("Unexpected viewer cell type count.")
            with ThreadPoolExecutor(12) as pool:
                for result in pool.map(fetch, (X + f"{i}.0" for i in range(len(labels)))):
                    store(result)
            out.writestr(zipfile.ZipInfo("generations.json"),
                         json.dumps(dict(source=ROOT, objects=manifest), sort_keys=True).encode())
        os.link(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def compare(release, capture_file):
    with release.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != ARCHIVE_SHA:
            raise ValueError("Unexpected published matrix archive.")
    with tarfile.open(release, "r|gz") as archive:
        members = {}
        for item in archive:
            prefix = "Mapping_Matrices/Puck_Num_01.mapping."
            if item.name.startswith(prefix):
                members[item.name[len(prefix):]] = archive.extractfile(item).read()
            if len(members) == 3:
                break
    labels = [s.split("=", 1)[1] for s in gzip.decompress(members["MappedCellTypes.txt.gz"]).decode().splitlines()]
    metadata = csv.DictReader(io.StringIO(gzip.decompress(members["metadata.tsv.gz"]).decode()), delimiter="\t")
    n, k, row, col, scores = matrix(members["mtx.gz"])
    order = np.argsort(col, kind="stable")
    row, col, scores = row[order], col[order], scores[order]
    bounds = np.searchsorted(col, np.arange(k + 1))
    count_nonzero, disagree_zero, disagree_ge, disagree_gt, difference = 0, 0, 0, 0, 0.0
    with zipfile.ZipFile(capture_file) as src:
        manifest = json.loads(src.read("generations.json"))
        expected = set(CORE) | {X + f"{i}.0" for i in range(k)}
        if manifest["source"] != ROOT or set(manifest["objects"]) != expected or len(src.infolist()) != len(expected) + 1:
            raise ValueError("Incomplete viewer snapshot.")
        def read(name):
            blob = src.read(name)
            spec = manifest["objects"][name]
            if not spec["generation"].isdigit() or hashlib.sha256(blob).hexdigest() != spec["sha256"] or len(blob) != spec["bytes"]:
                raise ValueError("Viewer chunk checksum differs: " + name)
            return blob
        if json.loads(read(CORE[0]))["cellOptions"] != labels:
            raise ValueError("Published cluster labels differ between deposits.")
        coords = list(csv.DictReader(io.StringIO(read(CORE[1]).decode()), delimiter=":"))
        meta_regions = [r["CCF_Name"] for r in metadata]
        if n != len(coords) or n != len(meta_regions):
            raise ValueError("Published bead axis lengths differ.")
        matching_regions = sum(m["rname"] == r for m, r in zip(coords, meta_regions))
        missing_placeholder = sum(m["rname"] == "NA" and r == "" for m, r in zip(coords, meta_regions))
        desc = json.loads(read(CORE[2]))
        if (desc["shape"][0] < k or desc["shape"][1] != n or desc["chunks"] != [1, n]
                or desc["zarr_format"] != 2 or desc["order"] != "C" or desc["dtype"] != "<f4" or desc["filters"]):
            raise ValueError("Unexpected viewer array layout.")
        codec = numcodecs.get_codec(desc["compressor"])
        for i in range(k):
            actual = np.frombuffer(codec.decode(read(X + f"{i}.0")), dtype=desc["dtype"])
            expected_values = np.zeros(n)
            lo, hi = bounds[i:i + 2]
            expected_values[row[lo:hi]] = scores[lo:hi]
            if actual.shape != (n,) or not np.isfinite(actual).all():
                raise ValueError(f"Malformed viewer score vector {i}.")
            count_nonzero += int(np.count_nonzero(actual))
            disagree_zero += int(np.count_nonzero((actual != 0) != (expected_values != 0)))
            disagree_ge += int(np.count_nonzero((actual >= np.float32(.3)) != (expected_values >= .3)))
            disagree_gt += int(np.count_nonzero((actual > np.float32(.3)) != (expected_values > .3)))
            difference = max(difference, float(np.max(np.abs(actual - expected_values))))
    with capture_file.open("rb") as f:
        snapshot_hash = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(paper="P055", doi="10.1038/s41586-023-06818-7", puck_number=1, archive_sha256=ARCHIVE_SHA,
                viewer=ROOT, snapshot_sha256=snapshot_hash, objects=len(manifest["objects"]),
                cell_type_labels_compared=k, beads_compared=n, bead_cluster_pairs=k*n,
                matched_ccf_names_in_bead_order=matching_regions, blank_to_NA_ccf_names=missing_placeholder,
                other_ccf_name_differences=n-matching_regions-missing_placeholder, published_nonzero_scores=len(scores),
                viewer_nonzero_scores=count_nonzero, nonzero_disagreements=disagree_zero,
                ge_0_3_disagreements=disagree_ge, gt_0_3_disagreements=disagree_gt,
                maximum_absolute_difference=difference, numpy=np.__version__, numcodecs=numcodecs.__version__,
                interpretation="Comparison of the author-released Matrix Market decimals with the viewer float32 score rows, retaining Matrix Market bead order. The viewer also contains rows for broader groups, excluded from this cluster comparison.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="task", required=True)
    sub.add_parser("capture").add_argument("snapshot", type=Path)
    compare_args = sub.add_parser("compare")
    compare_args.add_argument("release", type=Path)
    compare_args.add_argument("snapshot", type=Path)
    compare_args.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.task == "capture":
        capture(args.snapshot)
    else:
        if args.receipt.exists():
            parser.error("Choose a fresh receipt.")
        record = compare(args.release, args.snapshot)
        with args.receipt.open("x") as out:
            json.dump(record, out, indent=2)
            out.write("\n")
