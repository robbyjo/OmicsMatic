"""Replay the Java SpaGE command on a public mouse benchmark and compare the original predictor output."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


def sha(path):
    with path.open("rb") as reader:
        digest = hashlib.sha256()
        for block in iter(lambda: reader.read(2**20), b""):
            digest.update(block)
        return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--direct", required=True, type=Path)
    parser.add_argument("--case", required=True, help="release-pvs-size-operation, e.g. upstream-30-full-predict")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    release, factors, size, mode = args.case.split("-", 3)
    if mode not in ("predict", "leave-one-out") or size not in ("small", "full"):
        raise ValueError("Unknown case")
    prefix = "small-" if size == "small" else ""
    measured = args.inputs / (prefix + "spatial.tsv.gz")
    reference = args.inputs / (prefix + "reference.tsv.gz")
    targets = args.inputs / ("novel.txt" if mode == "predict" else "held.txt")
    original = args.direct / args.case / "predictions.tsv"
    if not original.is_file():
        raise FileNotFoundError(original)
    args.out.mkdir(parents=True, exist_ok=False)
    java = ["java", "-Xmx2500m", "-jar", str(args.jar.resolve()), "spage"]
    work = args.out / "native"
    with (args.out / "predict.log").open("w") as log:
        subprocess.run(java + [mode, "--spatial", str(measured), "--reference", str(reference),
                               "--n-pv", factors, "--genes", str(targets), "--out", str(work)],
                       check=True, stdout=log, stderr=subprocess.STDOUT)
    def table(path):
        return pd.read_csv(path, sep="\t", dtype={"cell_id": str}, index_col="cell_id")
    left, right = table(work / "predictions.tsv"), table(original)
    assert left.index.equals(right.index) and left.columns.equals(right.columns)
    assert np.isfinite(left).all().all() and np.isfinite(right).all().all()
    delta = np.abs(left.to_numpy() - right.to_numpy())
    report = {
        "case": args.case, "release": release, "principal_vectors_requested": int(factors),
        "spatial_cells": len(left), "reference_cells": len(table(reference)), "genes": list(left.columns),
        "predictions_compared": int(delta.size), "max_absolute_difference": float(delta.max()),
        "mean_absolute_difference": float(delta.mean()),
        "per_gene_max_absolute_difference": dict(zip(left.columns, delta.max(axis=0).tolist())),
        "raw_prediction_tolerance": 1e-8,
        "input_sha256": {p.name: sha(p) for p in [measured, reference, targets]},
        "jar_sha256": sha(args.jar), "original_output_sha256": sha(original),
        "java_output_sha256": sha(work / "predictions.tsv"),
    }
    report["raw_prediction_pass"] = bool(delta.max() <= report["raw_prediction_tolerance"])
    if mode == "leave-one-out":
        accuracy = args.out / "evaluation"
        with (args.out / "evaluate.log").open("w") as log:
            subprocess.run(java + ["evaluate", "--measured", str(measured), "--predictions",
                                   str(work/"predictions.tsv"), "--out", str(accuracy)],
                           check=True, stdout=log, stderr=subprocess.STDOUT)
        native = pd.read_csv(accuracy/"gene-accuracy.tsv", sep="\t").set_index("gene")
        direct = pd.read_csv(original.with_name("metrics.tsv"), sep="\t").set_index("gene")
        assert native.index.equals(direct.index) and (native.complete_pairs == direct.n).all()
        report["rank_correlations"] = {g: {"java": float(native.at[g, "spearman"]),
                                           "upstream": float(direct.at[g, "spearman"])} for g in native.index}
        report["max_absolute_rho_difference"] = float(abs(native.spearman - direct.spearman).max())
    report["status"] = "PASS" if report["raw_prediction_pass"] else "DISCREPANCY"
    (args.out/"comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(args.case, report["status"], delta.size, delta.max())
    return 0 if report["raw_prediction_pass"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
