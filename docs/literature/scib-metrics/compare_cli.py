# SPDX-License-Identifier: GPL-3.0-or-later
"""Run a packaged benchmark and compare every score and metric family with direct Python results."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


def run(args):
    profile = args.profile
    source = args.fixture / ("duplicates.h5ad" if profile == "r020" else "control.h5ad")
    command = [args.java, "-jar", str(args.jar), "scib-metrics", "original", "--edition", args.edition,
               "--profile", profile, "--h5ad", str(source), "--batch-col", "batch", "--label-col", "label",
               "--embeddings", "baseline,integrated", "--pre-embedding", "baseline", "--python", args.python,
               "--hash-seed", "0", "--n-jobs", "1", "--out", str(args.out), "--no-config", "--no-log"]
    if profile == "r020":
        command.extend(["--leiden-seed", "27"])
    subprocess.run(command, check=True)
    for kind in ("raw", "scaled"):
        file = "scores-" + kind + ".tsv"
        expected = pd.read_csv(args.reference / file, sep="\t", index_col="Embedding")
        actual = pd.read_csv(args.out / file, sep="\t", index_col="Embedding")
        assert list(expected.columns) == list(actual.columns)
        assert list(expected.index) == list(actual.index)
        assert expected.loc["Metric Type"].equals(actual.loc["Metric Type"])
        x = expected.drop(index="Metric Type").to_numpy(dtype=float)
        y = actual.drop(index="Metric Type").to_numpy(dtype=float)
        np.testing.assert_array_equal(np.isnan(x), np.isnan(y))
        np.testing.assert_allclose(x, y, atol=2e-5, rtol=2e-5, equal_nan=True)
        print(profile, kind, x.shape, "maximum absolute error", float(np.nanmax(np.abs(x-y))))
    info = json.loads((args.out / "runtime.json").read_text())
    assert info["n_cells"] == 384 and info["n_embeddings"] == 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edition", choices=["0.3.3", "0.5.0"], default="0.3.3")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--python", required=True)
    parser.add_argument("--fixture", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--profile", choices=["standard","r020"], required=True)
    parser.add_argument("--out", required=True, type=Path)
    run(parser.parse_args())
