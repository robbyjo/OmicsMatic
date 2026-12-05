"""Compare the complete original and Java-dispatched Tangram outputs on each public control."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scanpy as sc


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            h.update(block)
    return h.hexdigest()


def numeric(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Output arrays differ in shape or contain nonfinite values")
    delta = np.abs(a.astype(float) - b.astype(float))
    if not np.allclose(a, b, rtol=1e-6, atol=1e-8):
        raise ValueError("Values differ (maximum absolute error %g)" % delta.max())
    return dict(values=int(a.size), exactly_equal=int(np.count_nonzero(a == b)), max_absolute_error=float(delta.max()))


def run(work, name, original):
    ref = work / original
    adapter = work / ("packaged-" + name) / "results"
    out = dict(reference=json.loads((ref / "ORIGINAL.json").read_text()), runtime=json.loads((adapter / "runtime.json").read_text()))
    for name_h5, key in (("mapping.h5ad", "mapping_probabilities"), ("gene-expression.h5ad", "projected_expression")):
        a, b = [sc.read_h5ad(d / name_h5) for d in (ref, adapter)]
        if not a.obs_names.equals(b.obs_names) or not a.var_names.equals(b.var_names):
            raise ValueError("AnnData axes differ: " + key)
        if key == "mapping_probabilities":
            if not np.array_equal(a.obs["subclass_label"].astype(str), b.obs["subclass_label"].astype(str)):
                raise ValueError("Mapping row labels differ")
            h1, h2 = a.uns["training_history"], b.uns["training_history"]
            if set(h1) != set(h2):
                raise ValueError("Training history fields differ")
            # Some upstream fields contain text or its literal NaN placeholder.
            for field in h1:
                if not np.array_equal(np.asarray(h1[field]).astype(str), np.asarray(h2[field]).astype(str)):
                    raise ValueError("Training histories differ: " + field)
        elif not np.array_equal(a.var["is_training"], b.var["is_training"]):
            raise ValueError("Projected expression training flags differ")
        out[key] = numeric(a.X, b.X)
        if key == "projected_expression" and (~a.var["is_training"].astype(bool)).any():
            held = ~a.var["is_training"].astype(bool).to_numpy()
            out["held_out_expression"] = numeric(a.X[:, held], b.X[:, held])
    tables = [pd.read_csv(d / "cell-type-scores.tsv", delimiter="\t", index_col=0) for d in (ref, adapter)]
    a, b = tables
    if a.index.name != "spot_id" or b.index.name != "spot_id" or not a.index.equals(b.index) or not a.columns.equals(b.columns):
        raise ValueError("Spatial annotation score axes differ")
    out["annotation_scores"] = numeric(a, b)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    report = dict(upstream_commit="5026048e8d057f1f54ec26fa9115c693a4caf09d",
                  jar_sha256=sha(args.work / "tangram.jar"),
                  cluster_control=run(args.work, "clusters", "original"), cell_control=run(args.work, "cells", "cell-control"))
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
