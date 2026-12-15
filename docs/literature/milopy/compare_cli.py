# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the packaged original and native operations against the direct Python tables."""
import argparse
from pathlib import Path
import subprocess

import pandas as pd
from scipy.io import mmread


def compare_table(actual, expected, columns=None):
    a = pd.read_csv(actual, sep="\t", float_precision="round_trip")
    b = pd.read_csv(expected, sep="\t", float_precision="round_trip")
    if columns:
        b = b[columns]
    pd.testing.assert_frame_equal(a, b, check_dtype=False, check_exact=False, rtol=2e-12, atol=3e-15)


def compare_matrix(actual, expected):
    a, b = (mmread(str(path)).tocsr() for path in (actual, expected))
    if a.shape != b.shape or (a != b).nnz:
        raise AssertionError(f"Differing sparse matrices {actual} and {expected}")


def invoke(args, case, operation, options):
    destination = args.out / (case + "-" + operation)
    command = [args.java, "-jar", str(args.jar), "milopy", operation, "--edition", args.edition]
    for key, value in options.items():
        command.extend(["--" + key, str(value)])
    command.extend(["--out", str(destination), "--no-config", "--no-log"])
    subprocess.run(command, check=True)
    return destination


def check(args, case, graph_key, prop, seed, fit=False, contrast=False):
    data = args.data
    reference = data / ("reference-" + args.edition + "-" + case)
    options = {"python": args.python, "h5ad": data / "input.h5ad", "stage": "da" if fit else "counts",
               "sample-col": "sample", "seed": seed, "prop": prop}
    if graph_key:
        options["neighbors-key"] = graph_key
    if fit:
        options["design"] = "~ condition + age" if contrast else "~ condition"
    if contrast:
        options.update({"model-contrasts": "conditioncase-conditioncontrol", "subset-samples": data / "subset.tsv"})
    original = invoke(args, case, "original", options)
    for file in ("cells.tsv", "samples.tsv", "neighborhoods.tsv"):
        compare_table(original / file, reference / file)
    for file in ("membership.mtx", "counts.mtx"):
        compare_matrix(original / file, reference / file)
    # The older release reads the default embedding even for a named graph.
    matrix_prefix = graph_key + "_" if graph_key else ""
    coords_prefix = matrix_prefix if args.edition == "0.1.1" else ""
    graph = invoke(args, case, "neighborhoods", {
        "cells": data / "cells.tsv", "embedding": data / (coords_prefix + "coordinates.tsv"),
        "connectivities": data / (matrix_prefix + "connectivities.mtx"),
        "distances": data / (matrix_prefix + "distances.mtx"), "precision": "float64", "seed": seed, "prop": prop,
    })
    compare_matrix(graph / "membership.mtx", reference / "membership.mtx")
    compare_table(graph / "cells.tsv", reference / "cells.tsv", ["cell", "nhood_ixs_random", "nhood_ixs_refined"])
    compare_table(graph / "neighborhoods.tsv", reference / "neighborhoods.tsv")
    counts = invoke(args, case, "counts", {
        "membership": graph / "membership.mtx", "cells": graph / "cells.tsv",
        "neighborhoods": graph / "neighborhoods.tsv", "metadata": data / "cells.tsv", "sample-col": "sample",
    })
    compare_matrix(counts / "counts.mtx", reference / "counts.mtx")
    compare_table(counts / "samples.tsv", reference / "samples.tsv")
    if fit:
        compare_table(original / "da.tsv", reference / "da.tsv")
        fdr = invoke(args, case, "spatial-fdr", {"table": original / "da.tsv"})
        compare_table(fdr / "spatial-fdr.tsv", reference / "da.tsv", ["index_cell","PValue","kth_distance","SpatialFDR"])
    print(f"Verified {args.edition} {case}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--python", required=True, help="Python executable with the requested original milopy edition")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--edition", required=True, choices=["0.0.999", "0.1.1"])
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    check(args, "default", None, 0.1, 42)
    check(args, "named", "scvi", 0.31, 73)
    check(args, "base-da", None, 0.35, 42, fit=True)
    check(args, "contrast", "scvi", 0.25, 73, fit=True, contrast=True)
