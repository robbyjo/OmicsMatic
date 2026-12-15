"""Count atlas samples contributing a minimum number of cells per annotated cell type."""
import argparse
import hashlib
import json

import h5py
import numpy as np


def counts(handle, minimum):
    fields = {}
    for key in ("level_1_annot", "level_2_annot", "age_unified", "sampleID"):
        category = handle["obs"][key]
        codes = category["codes"][:]
        if key != "age_unified" and np.any(codes < 0):
            raise ValueError(f"Missing {key} values require explicit review.")
        labels = category["categories"].asstr()[:].tolist()
        fields[key] = (codes, labels, {
            "missing_cells": int(np.count_nonzero(codes < 0)),
            "codes_dtype": str(codes.dtype),
            "codes_sha256": hashlib.sha256(codes.tobytes()).hexdigest(),
            "categories_sha256": hashlib.sha256(json.dumps(labels, ensure_ascii=False).encode()).hexdigest(),
        })
    age, age_labels, _ = fields["age_unified"]
    excluded = ["14-20_second_trimester", "23-31_preterm", "6-13_first_trimester"]
    # The original negated isin filter also retains cells with missing age.
    keep = ~np.isin(age, [age_labels.index(s) for s in excluded])
    samples, sample_labels, _ = fields["sampleID"]
    width = len(sample_labels)
    summaries = {}
    for level in ("level_1_annot", "level_2_annot"):
        groups, names, _ = fields[level]
        joint = groups.astype(np.int64) * width + samples
        for label, selected in (("all", joint), ("postnatal", joint[keep])):
            table = np.bincount(selected, minlength=len(names) * width).reshape(len(names), width)
            summaries[f"{level}_{label}"] = {
                name: int(sum(row >= minimum)) for name, row in zip(names, table)
            }
    return {"minimum_cells": minimum, "total_cells": len(age), "cells_after_age_filter": int(keep.sum()),
            "sample_categories": width, "excluded_age_categories": excluded,
            "columns": {key: val[2] for key, val in fields.items()}, "samples": summaries}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas", help="Public healthy reference H5AD")
    parser.add_argument("--minimum-cells", type=int, default=10)
    args = parser.parse_args()
    if args.minimum_cells < 1:
        parser.error("The minimum number of cells must be positive.")
    with h5py.File(args.atlas, "r") as atlas:
        print(json.dumps(counts(atlas, args.minimum_cells), ensure_ascii=False, indent=2))
