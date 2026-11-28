#!/usr/bin/env python
"""Copyright 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later.

Capture complete original CADD1.6 model/matrix operations for an independent audit.
Run only in the separately source-bound Python2 scientific environment. This
exports evidence; it neither replaces the original workflow nor admits a result.
The caller binds the original model, imputed input, this script and all runtimes.
"""
from __future__ import print_function
import argparse
import hashlib
import json
import os
import sys
import traceback
import numpy as np
import pandas as pd
from sklearn.externals import joblib


def fingerprint(path):
    digest = hashlib.sha256()
    count = 0
    with open(path, "rb") as stream:
        while True:
            data = stream.read(8 * 1024 * 1024)
            if not data:
                break
            count += len(data)
            digest.update(data)
    return {"bytes": count, "sha256": digest.hexdigest()}


def write(path, value):
    with open(path, "wb") as stream:
        stream.write((json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8"))


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--imputed", required=True)
parser.add_argument("--model", required=True)
parser.add_argument("--assembly", choices=["GRCh37", "GRCh38"], required=True)
parser.add_argument("--maximum-rows", type=int, required=True)
parser.add_argument("--out", required=True)
args = parser.parse_args()
if args.maximum_rows < 1:
    raise ValueError("Positive whole-matrix row capacity required")
for path in [args.imputed, args.model]:
    if not os.path.isabs(path) or os.path.realpath(path) != path or not os.path.isfile(path):
        raise ValueError("Require complete canonical original input/model files: " + path)
if not os.path.isabs(args.out) or os.path.realpath(os.path.dirname(args.out)) != os.path.dirname(args.out):
    raise ValueError("Require a new output directory under an existing canonical owned parent")
os.mkdir(args.out)
try:
    before = {"imputed": fingerprint(args.imputed), "model": fingerprint(args.model)}
    model, scaler = joblib.load(args.model)
    expected = 1029 if args.assembly == "GRCh37" else 1028
    if (model.coef_.shape != (1, expected) or model.intercept_.shape != (1,)
            or scaler.scale_.shape != (expected,) or scaler.mean_.shape != (expected,)
            or scaler.var_.shape != (expected,) or scaler.with_mean
            or not scaler.with_std or scaler.copy):
        raise ValueError("Original complete CADD1.6 linear model/scaler contract differs")
    parameters = {"assembly": args.assembly, "features": expected,
                  "source_model_sha256": before["model"]["sha256"],
                  "with_mean": bool(scaler.with_mean), "with_std": bool(scaler.with_std),
                  "copy": bool(scaler.copy), "intercept": float(model.intercept_[0]).hex()}
    for key, values in [("coefficients", model.coef_.ravel()), ("scales", scaler.scale_),
                        ("means", scaler.mean_), ("variances", scaler.var_)]:
        parameters[key] = [float(value).hex() for value in values]
    write(os.path.join(args.out, "model-parameters.json"), parameters)
    rows = 0
    chunks = 0
    with open(os.path.join(args.out, "source-input-f32.bin"), "wb") as original, \
            open(os.path.join(args.out, "source-scaled-f32.bin"), "wb") as scaled, \
            open(os.path.join(args.out, "source-raw-f64.bin"), "wb") as raw, \
            open(os.path.join(args.out, "source-raw-tokens.txt"), "wb") as tokens:
        try:
            # These are the original prediction script's parser, chunk size,
            # matrix construction, in-place scaler and decision operation.
            for chunk in pd.read_csv(args.imputed, chunksize=100000, dtype=np.float32, header=None):
                matrix = np.array(chunk)
                if matrix.ndim != 2 or matrix.shape[1] != expected:
                    raise ValueError("Incomplete or changed original feature-column population")
                rows += matrix.shape[0]
                chunks += 1
                if rows > args.maximum_rows:
                    raise ValueError("Complete original matrix row capacity exceeded; no subset exported")
                matrix.astype("<f4", copy=False).tofile(original)
                scaler.transform(matrix)
                matrix.astype("<f4", copy=False).tofile(scaled)
                decision = model.decision_function(matrix).flatten()
                if decision.shape != (matrix.shape[0],):
                    raise ValueError("Original model output row population differs")
                decision.astype("<f8", copy=False).tofile(raw)
                for value in decision:
                    tokens.write((str(value) + "\n").encode("ascii"))
        except pd.errors.EmptyDataError:
            print("Original imputed matrix is empty; exported zero rows, no negative biological inference.", file=sys.stderr)
    after = {"imputed": fingerprint(args.imputed), "model": fingerprint(args.model)}
    if before != after:
        raise ValueError("Original complete model or imputed matrix changed during capture")
    names = ["model-parameters.json", "source-input-f32.bin", "source-scaled-f32.bin",
             "source-raw-f64.bin", "source-raw-tokens.txt"]
    files = {name: fingerprint(os.path.join(args.out, name)) for name in names}
    if (files["source-input-f32.bin"]["bytes"] != rows * expected * 4
            or files["source-scaled-f32.bin"]["bytes"] != rows * expected * 4
            or files["source-raw-f64.bin"]["bytes"] != rows * 8):
        raise ValueError("Complete exported binary shape differs")
    write(os.path.join(args.out, "COMPLETED.json"), {
        "status": "COMPLETE_ORIGINAL_SCORING_EVIDENCE_EXPORT_ONLY", "assembly": args.assembly,
        "rows": int(rows), "features": expected, "chunks": chunks, "source_chunksize": 100000,
        "entire_model_and_matrix": True, "inputs_before_after": before, "files": files,
        "python": sys.version, "numpy": np.__version__, "pandas": pd.__version__,
        "model_type": str(type(model)), "scaler_type": str(type(scaler)),
        "full_workflow_executed_by_this_helper": False, "analysis_result_admitted": False})
except BaseException as error:
    write(os.path.join(args.out, "FAIL2.json"), {
        "status": "FAIL2_NO_COMPLETE_SCORING_EVIDENCE", "cause": repr(error),
        "required_action": "Retain every partial file and original source/input/runtime. Correct the named model, matrix, numerical, schema or capacity cause; retry NEW output. Never shorten rows/features or repair source values."})
    with open(os.path.join(args.out, "failure.stacktrace"), "wb") as stream:
        stream.write(traceback.format_exc().encode("utf-8"))
    raise
