"""Qualify native scoring on deterministic software inputs and the unmodified released functions."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess

from export_models import COMMIT, FILES, INPUTS

ORIGINAL_SHA = "e5d4cf8cc60c089796cce19849b71d818e04d032d674467e69d8215f923afe4a"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(2**20), b""):
            h.update(part)
    return h.hexdigest()


def feature_rows(names):
    # Deliberate duplicates, exact-zero inputs, binary64 saturation in both
    # directions, signed input features, and source-defined NA/Inf handling.
    features = [[0]*6, [1]*6, [-1]*6, [2,3,4,5,6,7], [2,3,4,5,6,7],
                [1e300,1e300,0,1e300,0,0], [1e300,1e300,0,1e300,0,0],
                [0,0,1e300,0,1e300,1e300], ["NA","Inf","-Inf",0,0,0],
                [2.25,-1.5,.5,0,1.25,2.5], [3,2,5,1,8,13],
                [.01,.2,3,0,8,1e-75]]
    tpm = [0, 1, 1.5, .999, 1.001, 2, -1, 0, "NA", "Inf", 1.2, .5]
    return [dict(case_id="r" + str(i+1), CellType="A" if i % 2 == 0 else "B",
                 RNA_pseudobulkTPM=tpm[i], **dict(zip(names, row))) for i, row in enumerate(features)]


def qualify(original, work, jar):
    import numpy as np
    import pandas as pd
    import scipy
    import sklearn
    assert sklearn.__version__ == "1.2.1"
    script = original / "run_e2g_cv.py"
    assert digest(script) == ORIGINAL_SHA
    spec = importlib.util.spec_from_file_location("scoring_release", script)
    upstream = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(upstream)
    work.mkdir(parents=True, exist_ok=False)
    results = []
    for model, pins in INPUTS.items():
        source = original / model
        assert all(digest(source / f) == sha for f, sha in zip(FILES, pins))
        alias = "atac" if model.startswith("scATAC") else "multiome"
        names = pd.read_csv(source / FILES[0], sep="\t")["feature"]
        reference = pd.read_csv(source / FILES[2], sep="\t")
        # A single row is a distinct upstream (N - 1) degeneracy, assessed
        # separately via the actual release's output and the transaction status.
        for case, split, threshold, with_tpm, singleton in [
                ("threshold", False, 1, True, False), ("none", False, 0, True, False),
                ("missing-column", False, 1, False, False), ("grouped", True, 1, True, False),
                ("one-row", False, 0, False, True)]:
            stage = work / (alias + "-" + case)
            stage.mkdir()
            raw = feature_rows(names)
            if singleton:
                raw = raw[:1]
            if not with_tpm:
                for row in raw:
                    del row["RNA_pseudobulkTPM"]
            path = stage / "features.tsv.gz"
            with gzip.open(path, "wt", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(raw[0]), delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(raw)
            frame = pd.read_csv(path, sep="\t").replace([np.inf, -np.inf], np.nan).fillna(0)
            def apply(sub):
                out = upstream.make_e2g_predictions(sub.copy(), names, source / FILES[1], .01)
                out = upstream.qnorm_scores(out, reference, False)
                return upstream.filter_by_tpm(out, threshold, False)
            if split:
                expected = pd.concat([apply(sub) for _, sub in frame.groupby("CellType", sort=False)]).sort_index()
            else:
                expected = apply(frame)
            command = ["java", "-jar", str(jar), "sce2g", "score", "--features", str(path), "--model", alias,
                       "--id-columns", "case_id", "--epsilon", ".01", "--tpm-threshold", str(threshold),
                       "--out", str(stage / "native")]
            if split:
                command.extend(["--cell-type-column", "CellType"])
            with (stage / "packaged.log").open("x") as f:
                completed = subprocess.run(command, stdout=f, stderr=f)
            delivered = stage / "native/results/scores.tsv.gz"
            if not delivered.exists():
                raise ValueError("No packaged scores: " + case + "; inspect " + str(stage / "packaged.log"))
            observed = pd.read_csv(delivered, sep="\t", float_precision="round_trip")
            assert observed["case_id"].tolist() == expected["case_id"].tolist()
            assert observed["input_row"].tolist() == list(range(1, len(raw)+1))
            scores = [k for k in expected if k.startswith("E2G.Score")]
            assert {k for k in observed if k.startswith("E2G.Score")} == set(scores)
            compare = {}
            for k in scores:
                a, b = expected[k].to_numpy(), observed[k].to_numpy()
                assert np.array_equal(np.isfinite(a), np.isfinite(b))
                valid = np.isfinite(a)
                diff = np.abs(a[valid]-b[valid])
                error = float(diff.max()) if diff.size else 0
                assert error <= 1e-12
                compare[k] = dict(finite=int(valid.sum()), nan=int(np.isnan(a).sum()), max_abs=error)
            results.append(dict(model=alias, case=case, rows=len(raw), packaged_exit=completed.returncode,
                groups=2 if split else 1, tpm_threshold=threshold, tpm_column=with_tpm,
                original_exact_zero_probabilities=int((expected["E2G.Score"] == 0).sum()),
                original_exact_one_probabilities=int((expected["E2G.Score"] == 1).sum()), scores=compare))
    receipt = dict(source_commit=COMMIT, jar_sha256=digest(jar), source_scorer_sha256=ORIGINAL_SHA,
        packages={"scikit-learn": sklearn.__version__, "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
        scope="Deterministic software controls only; both original released power-law models.",
        maximum_numeric_tolerance=1e-12, cases=results)
    (work / "SOFTWARE-COMPARISON.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("jar", type=Path)
    args = parser.parse_args()
    qualify(args.original.resolve(), args.work.resolve(), args.jar.resolve())
