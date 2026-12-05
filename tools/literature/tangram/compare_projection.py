"""Compare a native projection of an existing Tangram 1.0.3 mapping with the unmodified Python function."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import tangram as tg
import tangram.utils


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def compare_table(path, expected):
    with path.open(encoding="utf-8", newline="") as stream:
        data = csv.reader(stream, delimiter="\t")
        header = next(data)
        labels = ["" if pd.isna(v) else str(v) for v in expected.columns]
        if header != ["spot_id"] + labels:
            raise ValueError("Column labels or order differ: " + str(path))
        exact = 0
        maximum = 0.0
        rows = 0
        for row in data:
            if (rows >= len(expected.index) or row[0] != str(expected.index[rows])
                    or len(row) != len(header)):
                raise ValueError("Spot identity, order or row width differs: " + str(path))
            values = np.array([float(v) if v else np.nan for v in row[1:]], dtype=np.float64)
            target = expected.iloc[rows].to_numpy(dtype=np.float64)
            if not np.all(np.isclose(values, target, rtol=1e-12, atol=1e-12, equal_nan=True)):
                raise ValueError("Numeric mismatch at " + row[0])
            finite = np.isfinite(target)
            maximum = max(maximum, np.max(np.abs(values[finite] - target[finite]), initial=0))
            exact += int(np.sum((values == target) | (np.isnan(target) & np.isnan(values))))
            rows += 1
        if rows != expected.shape[0]:
            raise ValueError("Incomplete native spot axis.")
    return dict(sha256=digest(path), matched_axes=True, values=rows * len(labels),
                numerically_exact_values=exact, max_absolute_error=maximum, atol=1e-12, rtol=1e-12)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("mapping", "spatial", "scores", "receipt"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--annotation", default="cell_type")
    p.add_argument("--threshold", type=float, default=0.5)
    p.add_argument("--original-scores", type=Path, help="Also compare an independently saved original TSV.")
    args = p.parse_args()
    if args.receipt.exists():
        p.error("Choose a new receipt.")
    version = importlib.metadata.version("tangram-sc")
    utils_hash = digest(tangram.utils.__file__)
    if version != "1.0.3" or utils_hash != "bb22f02952e5906ccad0b355bb571e7b490915df0505379e52c767aac1acd9d5":
        raise ValueError("Use the original Tangram 1.0.3 wheel.")
    mapping = anndata.read_h5ad(args.mapping)
    spatial = anndata.read_h5ad(args.spatial)
    tg.project_cell_annotations(mapping, spatial, annotation=args.annotation, threshold=args.threshold)
    expected = spatial.obsm["tangram_ct_pred"]
    if not all(dtype == np.float64 for dtype in expected.dtypes):
        raise ValueError("The original output dtype differs from the native floating-point profile.")
    record = dict(tangram_version=version, original_utils_sha256=utils_hash, mapping_sha256=digest(args.mapping),
                  spatial_sha256=digest(args.spatial), mapping_shape=list(mapping.shape), mapping_dtype=str(mapping.X.dtype),
                  scores_dtype="float64", annotation=args.annotation, threshold=args.threshold,
                  has_F_out="F_out" in mapping.obs, original_projected_columns=len(expected.columns),
                  native=compare_table(args.scores, expected))
    if args.original_scores:
        record["independent_original"] = compare_table(args.original_scores, expected)
    with args.receipt.open("x", encoding="utf-8") as stream:
        json.dump(record, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
