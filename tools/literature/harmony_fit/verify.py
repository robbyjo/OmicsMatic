#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native cell-embed Harmony fits with pinned single-threaded harmonypy."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import tempfile

# Configure numeric libraries before importing them. KMeans also uses OpenMP.
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import harmonypy
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from threadpoolctl import threadpool_limits

VERSIONS = {"harmonypy": "0.0.10", "numpy": "1.26.4", "pandas": "2.2.3",
            "scikit-learn": "1.3.2", "scipy": "1.11.4"}
META = "pbmc_3500_meta.tsv.gz"
PCS = "pbmc_3500_pcs.tsv.gz"
REFERENCE = {
    META: "4154245890ab9bdb69b439d62d216331553570c1e87fb574ec575ece4c56f6e7",
    PCS: "29a2c9640dfccebb59a2673ce07ed2a394530f287e518a15a11a35f00fd93d17",
}
ATOL, RTOL = 5e-8, 1e-9


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pbmc(folder):
    # The input PC file has no cell column. Attach metadata in the upstream
    # row order before independently shuffling the Java input metadata.
    meta = pd.read_csv(folder / META, sep="\t", dtype=str, keep_default_na=False)
    pcs = pd.read_csv(folder / PCS, sep="\t", float_precision="round_trip")
    require(pcs.shape == (3500, 30) and meta.shape == (3500, 2), "Unexpected PBMC dimensions")
    require(list(pcs.columns) == [f"PC{i+1}" for i in range(30)], "Invalid PBMC axes")
    require(meta.donor.nunique() == 3, "Invalid PBMC donors")
    ids = [f"{i+1}-{d}-{b}" for i, (d, b) in enumerate(zip(meta.donor, meta.cell))]
    return ids, pcs.to_numpy(dtype=float), meta[["donor"]]


def simulated(seed, n, p, multiple):
    rng = np.random.RandomState(seed)
    group = rng.choice(3, size=n, p=[0.6, 0.25, 0.15])
    batch = rng.randint(0, 4, size=n)
    x = rng.normal(size=(n, p)) + 0.35 * rng.normal(size=(3, p))[group]
    meta = pd.DataFrame({"donor": [f"D{d}" for d in group]})
    if multiple:
        meta["batch"] = [f"B{b}" for b in batch]
        x += 0.25 * rng.normal(size=(4, p))[batch]
    # The first normalization in this release divides by the signed maximum.
    x[0] = -np.abs(x[0]) - 0.125
    return [f"obs-{i+1}" for i in range(n)], x, meta


def invoke(args, matrix, metadata, columns, dest, settings, expected=0):
    command = [str(args.java), "-jar", str(args.jar), "cell-embed", "--method", "harmony",
               "--engine", "java", "--matrix", str(matrix), "--metadata", str(metadata),
               "--batch-columns", ",".join(columns), "--out", str(dest), "--no-config"]
    for key, value in settings.items():
        command.extend(["--" + key, ",".join(map(str, value)) if isinstance(value, list) else str(value)])
    proc = subprocess.run(command, capture_output=True, text=True, errors="replace", timeout=600)
    require(proc.returncode == expected, f"Expected exit {expected}, got {proc.returncode}: {proc.stderr[-600:]}")
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == expected, "Incorrect recorded status")
    if expected:
        require(not any(dest.rglob("*.tsv")), "Failed or skipped run exposed tables")
        marker = "FAIL2" if expected == 2 else "SKIP3"
        require(marker in (dest / "WARNINGS.md").read_text(encoding="utf-8"), "Missing failure guidance")


def read(path, fields):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(next(rows) == fields, f"{path.name} header differs")
        values = list(rows)
    require(all(len(row) == len(fields) for row in values), f"{path.name} row width differs")
    return values


def matrix_output(path, names, ids):
    rows = read(path, ["obs_id", *names])
    require([r[0] for r in rows] == ids, f"{path.name} cell identifiers or order differ")
    values = np.array([r[1:] for r in rows], dtype=float)
    require(np.isfinite(values).all(), f"Nonfinite value in {path.name}")
    return values


def compare(name, actual, expected):
    require(actual.shape == expected.shape and np.isfinite(expected).all(), f"Invalid {name} reference")
    np.testing.assert_allclose(actual, expected, atol=ATOL, rtol=RTOL, equal_nan=False, err_msg=name)
    return float(np.max(np.abs(actual - expected)))


def verify_case(args, folder, data, settings, failures=False):
    ids, x, meta = data
    folder.mkdir()
    pc_names = [f"PC{i+1}" for i in range(x.shape[1])]
    matrix, metadata, dest = folder / "matrix.tsv", folder / "meta.tsv", folder / "result"
    # Emit full precision and use the identical double values in the upstream call.
    pd.DataFrame(x, index=ids, columns=pc_names).to_csv(
        matrix, index_label="obs_id", sep="\t", float_format="%.17g", lineterminator="\n")
    shuffled = meta.set_axis(ids).sample(frac=1, random_state=97531)
    require(shuffled.index.tolist() != ids, "Metadata shuffle was ineffective")
    shuffled.to_csv(metadata, index_label="obs_id", sep="\t", lineterminator="\n")
    k = settings["clusters"]
    ref = harmonypy.run_harmony(x.T, meta.copy(), list(meta.columns), theta=settings["theta"],
                                lamb=settings["lambda"], sigma=settings["sigma"], nclust=k,
                                random_state=settings["seed"], max_iter_harmony=settings["iterations"],
                                verbose=False)
    invoke(args, matrix, metadata, meta.columns, dest, settings)
    coords = matrix_output(dest / "results.tsv", pc_names, ids)
    memberships = matrix_output(dest / "memberships.tsv", [f"cluster{i+1}" for i in range(k)], ids)
    require(((memberships >= 0) & (memberships <= 1)).all(), "Invalid membership probability")
    np.testing.assert_allclose(memberships.sum(axis=1), 1, rtol=0, atol=1e-12)
    # One global relabeling for the entire solution, never a separate match per cell.
    reference_cols, java_cols = linear_sum_assignment(cdist(ref.R, memberships.T, "sqeuclidean"))
    require(np.array_equal(reference_cols, np.arange(k)), "Incomplete cluster assignment")
    trace = read(dest / "objective.tsv", ["iteration", "objective", "kmeans_round"])
    require([row[0] for row in trace] == list(map(str, range(len(ref.objective_harmony)))),
            "Objective history length or iteration numbers differ")
    require([row[2] for row in trace] == ["NA", *map(str, ref.kmeans_rounds)],
            f"Zero-based clustering rounds differ from {ref.kmeans_rounds}")
    differences = {
        "corrected": compare("corrected", coords, ref.Z_corr.T),
        "memberships": compare("memberships", memberships[:, java_cols], ref.R.T),
        "objective": compare("objective", np.array([float(row[1]) for row in trace]),
                             np.asarray(ref.objective_harmony)),
    }
    stopped = bool(ref.check_convergence(1))
    increased = bool(ref.objective_harmony[-1] > ref.objective_harmony[-2])
    notice = dest / "WARNINGS.md"
    warnings = notice.read_text(encoding="utf-8") if notice.exists() else ""
    require(("iteration limit" in warnings) == (not stopped), "Incorrect iteration limit warning")
    require(("objective increase" in warnings) == (stopped and increased), "Incorrect stopping warning")
    if failures:
        duplicate = folder / "duplicate.tsv"
        lines = metadata.read_bytes().splitlines(keepends=True)
        duplicate.write_bytes(b"".join([*lines[:-1], lines[1]]))
        invoke(args, matrix, duplicate, meta.columns, folder / "bad", settings, 2)
        invoke(args, matrix, folder / "absent.tsv", meta.columns, folder / "missing", settings, 3)
    return dict(converged=stopped, objective_increased=increased, rows=len(ids), components=x.shape[1], variables=list(meta.columns), settings=settings,
                matrix_sha256=sha(matrix), shuffled_metadata_sha256=sha(metadata), max_abs=differences,
                kmeans_rounds=list(map(int, ref.kmeans_rounds)), objective_count=len(trace),
                permuted=bool(np.any(java_cols != reference_cols)),
                java_clusters_in_reference_order=(java_cols+1).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "reference", "report"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Supply a new report path")
    versions = {name: importlib.metadata.version(name) for name in VERSIONS}
    require(versions == VERSIONS, f"Use pinned dependencies {VERSIONS}, found {versions}")
    require({f: sha(args.reference / f) for f in REFERENCE} == REFERENCE, "PBMC reference hash mismatch")
    digest = sha(args.jar)
    plan = [
        ("unequal", simulated(31, 137, 7, False), 0, 5, 10, 0.1, [1], [1]),
        ("donor_batch", simulated(18, 263, 12, True), 42, 8, 10, 0.17, [1, 2], [1, 0.5]),
        ("capped", simulated(25, 113, 8, True), 7, 4, 1, 0.22, [0, 1.5], [2, 1]),
        ("pbmc", pbmc(args.reference), 42, 12, 10, 0.1, [1], [1]),
        ("pbmc_extended", pbmc(args.reference), 42, 12, 30, 0.1, [1], [1]),
    ]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="harmony-fit-") as tmp, threadpool_limits(limits=1):
        for name, data, seed, k, iterations, sigma, theta, ridge in plan:
            settings = {"seed": seed, "clusters": k, "iterations": iterations, "sigma": sigma,
                        "theta": theta, "lambda": ridge}
            cases[name] = verify_case(args, Path(tmp) / name, data, settings, name == "unequal")
            print(name, cases[name]["max_abs"], flush=True)
    require(digest == sha(args.jar) and {f: sha(args.reference / f) for f in REFERENCE} == REFERENCE,
            "JAR or reference changed during validation")
    report = dict(jar_sha256=digest, verifier_sha256=sha(Path(__file__)), reference_sha256=REFERENCE,
                  versions=versions, failure_exit_checks=[2, 3], cases=cases,
                  absolute_tolerance=ATOL, relative_tolerance=RTOL)
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
