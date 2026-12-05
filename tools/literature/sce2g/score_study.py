"""Compare complete original B-cell tables privately, using their released model and TPM setting."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from itertools import zip_longest

from export_models import COMMIT, INPUTS, FILES

STUDIES = {"atac": ("scATAC_powerlaw_v3", "PBMC_ATAC_17_B.tsv.gz",
                    "242c993b0ec8ab2338a03696dccf19ae98afaa04f8fbd27784d7d88061a8fb6b", 0),
           "multiome": ("multiome_powerlaw_v3", "PBMC_multiome_17_B.tsv.gz",
                       "7bc0912799211882bd8db85586c6ce8846c30cdd14543256eb53f4a562ea2d24", 1)}
SCORER = "e5d4cf8cc60c089796cce19849b71d818e04d032d674467e69d8215f923afe4a"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def project(path, features, target):
    columns = features + ["RNA_pseudobulkTPM", "CellType"]
    with gzip.open(path, "rb") as source, gzip.open(target, "xb", compresslevel=1) as out:
        header = source.readline().rstrip(b"\r\n").decode().split("\t")
        axes = [header.index(c) for c in columns]
        out.write(("source_row\t" + "\t".join(columns) + "\n").encode())
        for idx, raw in enumerate(source, 1):
            row = raw.rstrip(b"\r\n").split(b"\t")
            if len(row) != len(header):
                raise ValueError("Malformed row " + str(idx))
            out.write(str(idx).encode() + b"\t" + b"\t".join(row[i] for i in axes) + b"\n")


def run(original, work, model, step, jar):
    import numpy as np
    import pandas as pd
    import sklearn
    edition, filename, pin, tpm = STUDIES[model]
    source = original / edition
    table = original / filename
    assert sklearn.__version__ == "1.2.1" and pd.__version__ == "1.5.3"
    assert sha(original / "run_e2g_cv.py") == SCORER and sha(table) == pin
    assert all(sha(source / f) == h for f, h in zip(FILES, INPUTS[edition]))
    data = work / "features.tsv.gz"
    direct = work / "direct.tsv.gz"
    packaged = work / "packaged"
    fields = ["E2G.Score", "E2G.Score.qnorm"] + (["E2G.Score.qnorm.ignoreTPM"] if tpm else [])
    if step == "original":
        work.mkdir(parents=True, exist_ok=False)
        features = pd.read_csv(source / FILES[0], sep="\t")["feature"].tolist()
        project(table, features, data)
        with (work / "original.log").open("x") as log:
            subprocess.run([sys.executable, original / "run_e2g_cv.py", "--predictions", data,
                            "--feature_table_file", source / FILES[0], "--trained_model", source / FILES[1],
                            "--model_dir", source, "--epsilon", "0.01", "--tpm_threshold", str(tpm),
                            "--crispr_benchmarking", "False", "--output_file", direct], stdout=log, stderr=log, check=True)
        return
    if not jar:
        raise ValueError("The native and comparison stages require --jar.")
    if step == "native":
        with (work / "native.log").open("x") as log:
            subprocess.run(["java", "-Xmx8g", "-jar", jar, "sce2g", "score", "--features", data,
                            "--model", model, "--id-columns", "source_row,CellType", "--epsilon", "0.01",
                            "--tpm-threshold", str(tpm), "--out", packaged], stdout=log, stderr=log, check=True)
        return
    chunks = lambda path, names: pd.read_csv(path, sep="\t", usecols=names,
        chunksize=100000, float_precision="round_trip")
    threshold = {"atac": 0.174, "multiome": 0.177}[model]
    def compare_paths(left_path, right_path, left_axes, right_axes):
        stats = {s: {"finite_pairs": 0, "exact": 0, "nonfinite_mismatches": 0, "max_abs": 0.0,
                     "above_absolute_1e_12": 0} for s in fields}
        n = 0
        calls = dict(at_or_above_threshold_left=0, at_or_above_threshold_right=0, decisions_different=0)
        for left, right in zip_longest(chunks(left_path, fields + left_axes), chunks(right_path, fields + right_axes)):
            assert left is not None and right is not None and len(left) == len(right)
            assert (left["CellType"].to_numpy() == right["CellType"].to_numpy()).all()
            rows = np.arange(n+1, n+len(left)+1)
            for frame in (left, right):
                for col in ("input_row", "source_row"):
                    if col in frame: assert np.array_equal(frame[col].to_numpy(), rows)
            for s in fields:
                x, y = left[s].to_numpy(), right[s].to_numpy()
                finite = np.isfinite(x) & np.isfinite(y)
                diff = np.abs(x[finite] - y[finite])
                stats[s]["finite_pairs"] += int(finite.sum())
                stats[s]["exact"] += int((diff == 0).sum())
                stats[s]["nonfinite_mismatches"] += int((~finite & ~((x == y) | (np.isnan(x) & np.isnan(y)))).sum())
                stats[s]["max_abs"] = max(stats[s]["max_abs"], float(diff.max()) if len(diff) else 0)
                stats[s]["above_absolute_1e_12"] += int((diff > 1e-12).sum())
            x = left["E2G.Score.qnorm"].to_numpy() >= threshold
            y = right["E2G.Score.qnorm"].to_numpy() >= threshold
            calls["at_or_above_threshold_left"] += int(x.sum())
            calls["at_or_above_threshold_right"] += int(y.sum())
            calls["decisions_different"] += int((x != y).sum())
            n += len(left)
        return dict(rows=n, axes="all source rows in released order, CellType checked", scores=stats,
                    threshold=threshold, decisions=calls)
    native_scores = packaged / "results/scores.tsv.gz"
    result = dict(source_commit=COMMIT, model=edition, jar_sha256=sha(jar), tpm_threshold=tpm,
        direct_vs_published=compare_paths(direct, table, ["source_row", "CellType"], ["CellType"]),
        native_vs_direct=compare_paths(native_scores, direct, ["input_row", "source_row", "CellType"],
                                       ["source_row", "CellType"]),
        native_vs_published=compare_paths(native_scores, table, ["input_row", "source_row", "CellType"], ["CellType"]))
    (work / "study-comparison.private.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("model", choices=STUDIES)
    parser.add_argument("step", choices=("original", "native", "compare"))
    parser.add_argument("--jar", type=Path)
    args = parser.parse_args()
    run(args.original, args.work, args.model, args.step, args.jar)
