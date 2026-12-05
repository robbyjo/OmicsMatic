"""Compare P117 direct and packaged full-mode fits and independently check normalized published weights."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

SECTIONS = ("A1", "B1", "C1", "D1")


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(4 * 1024**2), b""):
            sha.update(chunk)
    return sha.hexdigest()


def table(path):
    with path.open(newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        names = next(reader)
        types = names[1:]
        if not types or len(set(types)) != len(types):
            raise ValueError("Missing or repeated cell types: " + str(path))
        spots = []
        data = []
        for row in reader:
            if len(row) != len(names) or not row[0]:
                raise ValueError("Invalid weight row: " + str(path))
            spots.append(row[0])
            data.append([float(v) if v not in {"", "NA", "NaN"} else np.nan for v in row[1:]])
        if len(spots) != len(set(spots)) or not spots:
            raise ValueError("Empty or duplicated spots: " + str(path))
    return spots, types, np.array(data)


def compare(section, direct, packaged, prepared):
    direct = direct / section
    packaged = packaged / section
    source = direct / "original-weights.tsv"
    output = packaged / "results/weights.tsv"
    atlas = prepared / section / "published-weights.tsv"
    original_ids, labels, original = table(source)
    ids, types, fitted = table(output)
    if original_ids != ids or labels != types:
        raise ValueError("The two original-model fits have different axes")
    if not (np.isfinite(original).all() and np.isfinite(fitted).all() and (fitted >= 0).all() and (original >= 0).all()):
        raise ValueError("Invalid direct or packaged weights")
    pub_ids, pub_types, pub_weights = table(atlas)
    if set(pub_types) != set(types):
        raise ValueError("Published cell types differ")
    mappings = {s: i for i, s in enumerate(pub_ids)}
    aligned = pub_weights[[mappings[s] for s in ids]][:, [pub_types.index(t) for t in types]]
    complete = np.isfinite(aligned).all(axis=1)
    if not complete.any():
        raise ValueError("No complete published spot")
    norm = original[complete] / original[complete].sum(axis=1, keepdims=True)
    observed = aligned[complete]
    diff = np.abs(norm - observed)
    r_check = json.loads((direct / "study-comparison.json").read_bytes())
    top = int(np.sum(norm.argmax(axis=1) == observed.argmax(axis=1)))
    if (r_check["weights_compared"] != diff.size or top != r_check["matching_top_cell_type"]
            or abs(r_check["mean_absolute_difference"] - float(diff.mean())) > 1e-12):
        raise ValueError("Independent comparison disagrees with the original R calculation")
    delta = np.abs(original - fitted)
    profile = json.loads((packaged / "results/runtime.json").read_bytes())
    if profile["mode"] != "full" or profile["version"] != "2.2.1" or profile["seed"] != 117:
        raise ValueError("Unexpected package settings")
    products = [source, direct / "fitted.rds", direct / "study-comparison.json", output,
                packaged / "results/fitted.rds", packaged / "results/spot-status.tsv", packaged / "results/runtime.json"]
    return dict(section=section, input_spots=len(pub_ids), fitted_spots=len(ids), types=types,
                direct_packaged_values=int(delta.size), direct_packaged_max_abs=float(delta.max()),
                direct_packaged_mean_abs=float(delta.mean()), within_1e_minus_8=bool(np.all(delta < 1e-8)),
                independently_verified_study_comparison=r_check,
                retained_private_products=[dict(path=str(p), bytes=p.stat().st_size, sha256=digest(p)) for p in products])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("direct", type=Path)
    parser.add_argument("packaged", type=Path)
    parser.add_argument("prepared", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sections", nargs="+", choices=SECTIONS, default=list(SECTIONS))
    args = parser.parse_args()
    if args.output.exists() or len(set(args.sections)) != len(args.sections):
        parser.error("Choose a new file and unique sections")
    rows = [compare(s, args.direct, args.packaged, args.prepared) for s in args.sections]
    with args.output.open("x") as f:
        json.dump(dict(paper="P117", edition="2.2.1", mode="full", sections=rows), f, indent=2)
        f.write("\n")
