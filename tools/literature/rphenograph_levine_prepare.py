"""Restore the published transformed Levine13 cytometry benchmark and separate marker inputs from its reference labels."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
from urllib.request import Request, urlopen

COMMIT = "003f90cd059df74920de219fedbb8a6bcbeb9e2b"
FILES = {
    "Levine_13dim.txt": ("7bacf90dcb773a5e97f31cf0dae04fa9ed1ea1c7", 39285019),
    "population_names_Levine_13dim.txt": ("de17ffe4aae2481b7dab1ccc4d23c638e8fdd2e3", 487),
}
MARKERS = ["CD45", "CD45RA", "CD19", "CD11b", "CD4", "CD8", "CD34", "CD20", "CD33", "CD123", "CD38", "CD90", "CD3"]


def verify_files(directory, download):
    entries = {}
    for name, (blob, size) in FILES.items():
        path = directory / name
        url = f"https://raw.githubusercontent.com/lmweber/benchmark-data-Levine-13-dim/{COMMIT}/data/{name}"
        if download:
            with urlopen(Request(url, headers={"User-Agent": "OmicsMatic-reference-validation"}), timeout=90) as reader:
                data = reader.read()
            if len(data) != size or hashlib.sha1(f"blob {size}\0".encode() + data).hexdigest() != blob:
                raise ValueError(f"Downloaded {name} differs from published Git object")
            with path.open("xb") as writer:
                writer.write(data)
        data = path.read_bytes()
        if len(data) != size or hashlib.sha1(f"blob {size}\0".encode() + data).hexdigest() != blob:
            raise ValueError(f"Wrong byte count or Git blob for {name}")
        entries[name] = dict(bytes=size, git_blob=blob, sha256=hashlib.sha256(data).hexdigest(), url=url)
    return entries


def prepare(source, out, download):
    source.mkdir(parents=True, exist_ok=True)
    inputs = verify_files(source, download)
    out.mkdir(parents=True, exist_ok=False)
    markers = out / "markers.tsv"
    labels = out / "gating.tsv"
    counts = Counter()
    with (source / "Levine_13dim.txt").open(newline="") as data, markers.open("x", newline="") as matrix, labels.open("x", newline="") as truth:
        rows = csv.reader(data, delimiter="\t")
        if next(rows) != MARKERS + ["label"]:
            raise ValueError("Unexpected surface marker names or order")
        write_markers = csv.writer(matrix, delimiter="\t", lineterminator="\n")
        write_labels = csv.writer(truth, delimiter="\t", lineterminator="\n")
        write_markers.writerow(["cell", *MARKERS])
        write_labels.writerow(["cell", "manual_gate"])
        for index, fields in enumerate(rows, 1):
            if len(fields) != 14 or any(not math.isfinite(float(value)) for value in fields[:-1]):
                raise ValueError(f"Invalid measurements at source row {index}")
            # These identifiers describe source row positions. They are independent of cell type.
            cell = f"cell{index:06d}"
            write_markers.writerow([cell, *fields[:-1]])
            write_labels.writerow([cell, fields[-1]])
            counts[fields[-1]] += 1
    if sum(counts.values()) != 167044 or counts.get("NA") != 85297 or len(counts) != 25:
        raise ValueError(f"Unexpected cell or reference-gate counts: {dict(counts)}")
    record = dict(revision=COMMIT, inputs=inputs, transformations="Published arcsinh-transformed data, cofactor 5; no further scaling",
                  cells=sum(counts.values()), features=MARKERS, manual_gate_counts=dict(sorted(counts.items())),
                  labelled_cells=sum(counts.values()) - counts["NA"],
                  marker_table_sha256=hashlib.sha256(markers.read_bytes()).hexdigest(),
                  gating_table_sha256=hashlib.sha256(labels.read_bytes()).hexdigest())
    (out / "source.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    prepare(args.source, args.out, args.download)
