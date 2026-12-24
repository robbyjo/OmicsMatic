#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Project a held-out subset of SeuratObject's public PBMC example, using its stored PCs."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import check_project as check

URL = ("https://raw.githubusercontent.com/satijalab/seurat-object/"
       "b9a11fa46acc2142e142f08743b48c73a45b2742/data/pbmc_small.rda")
SHA = "b0532db6b5e09e9e2c6d61c880ad31eea96697bb92b4c44bcea3e972d54a1c74"
EXTRACT = """
input <- commandArgs(trailingOnly = TRUE)[1]
load(input)
x <- attr(attr(pbmc_small, "reductions")[["pca"]], "cell.embeddings")
stopifnot(identical(dim(x), c(80L,19L)), all(is.finite(x)))
writeBin(as.double(x), "pcs.bin", size = 8L, endian = "little")
cat(R.version.string)
"""


def run(args, folder):
    os.environ["NUMBA_CACHE_DIR"] = str(folder / "numba")
    check.check_runtime()
    import numpy as np
    import umap
    from sklearn.metrics import pairwise_distances

    r = folder / "extract.R"
    r.write_text(EXTRACT, encoding="utf-8")
    proc = subprocess.run([args.rscript, "--vanilla", r, args.data], cwd=folder,
                          text=True, capture_output=True, timeout=60)
    check.require(proc.returncode == 0, proc.stderr[-800:])
    pcs = np.fromfile(folder / "pcs.bin", dtype="<f8").reshape((80, 19), order="F")
    check.require(np.isfinite(pcs).all(), "Expected 80 finite 19-dimensional scores")
    holdout = np.arange(80) % 5 == 4
    train, query = pcs[~holdout].astype(np.float32), pcs[holdout].astype(np.float32)
    ref_ids = [f"row{i+1}" for i in np.flatnonzero(~holdout)]
    ids = [f"row{i+1}" for i in np.flatnonzero(holdout)]
    features = [f"PC{i+1}" for i in range(19)]
    axes = ["UMAP1", "UMAP2"]
    model = umap.UMAP(n_neighbors=8, random_state=317, transform_seed=42, n_jobs=1,
                      n_epochs=200, init="random", metric="euclidean").fit(train)
    ref = model.embedding_.copy()
    truth = model.transform(query)
    check.require(np.array_equal(ref, model.embedding_), "Reference coordinates changed upstream")
    model.transform_mode = "graph"
    graph = model.transform(query).tocoo()
    paths = [folder / s for s in ("ref.tsv", "query.tsv", "fixed.tsv")]
    check.write_matrix(paths[0], ref_ids, features, train)
    check.write_matrix(paths[1], ids, features, query)
    check.write_matrix(paths[2], ref_ids, axes, ref)
    command = [str(args.java), "-jar", str(args.jar), "cell-embed", "--method", "umap", "--engine", "java"]
    out, inputs, outputs = check.run_cli(command, folder, paths, "euclidean", 2, 200)
    observed = check.read_table(out / "results.tsv", ["obs_id", *axes])
    check.require([row[0] for row in observed] == ids, "Query order changed")
    native = np.asarray([row[1:] for row in observed], dtype=np.float64)
    check.require(np.isfinite(native).all() and np.isfinite(truth).all(), "Invalid coordinates")
    neighbors = check.read_table(out / "neighbors.tsv", check.NEIGHBOR_HEADER)
    check.require(len(neighbors) == graph.nnz == 128, "Expected 16 x 8 ranked edges")
    # NumPy's partial sort can select and order duplicate PC profiles differently.
    # Verify the dense search against the reference distances, record every label
    # disagreement, then rerun with the original exact upstream ranks.
    distances = pairwise_distances(query, train, metric=model._input_distance_func).astype(np.float32)
    ranked = np.argsort(distances, axis=1, kind="stable")[:, :8]
    other = graph.col.reshape(16, 8)
    check.require(np.array_equal(np.repeat(np.arange(16), 8), graph.row), "Unexpected graph order")
    different = []
    set_changes = sum(set(a) != set(b) for a, b in zip(ranked, other, strict=True))
    weight_error = 0.0
    with (folder / "ranked.tsv").open("x", encoding="utf-8", newline="\n") as stream:
        stream.write("cell\trank\tneighbor\tdistance\n")
        for p, row in enumerate(neighbors):
            i, j = divmod(p, 8)
            col, upstream = ranked[i, j], other[i, j]
            check.require(row[:3] == [ids[i], str(j+1), ref_ids[col]],
                          f"Incorrect query, rank or stable reference at edge {p}")
            check.require(np.float32(row[3]) == distances[i, col] == distances[i, upstream],
                          f"Unequal distances at edge {p}")
            if col != upstream:
                check.require(np.array_equal(train[col], train[upstream]), "Unequal PC profiles at a tie")
                different.append(dict(query=ids[i], rank=j+1, native=ref_ids[col], upstream=ref_ids[upstream]))
            weight_error = max(weight_error, abs(float(row[4]) - float(graph.data[p])))
            stream.write("\t".join(row[:4]) + "\n")
    check.require(weight_error <= check.LIMITS["max_abs_weight"], "Incorrect memberships")
    replay = subprocess.run([*command, "--query-knn", "ranked.tsv", "--reference-embedding",
                             "fixed.tsv", "--epochs", "200", "--out", "replay", "--no-config", "--no-log"],
                            cwd=folder, capture_output=True, text=True, timeout=180)
    check.require(replay.returncode == 0, replay.stderr[-800:])
    check.require(outputs == {s: check.digest(folder / "replay" / s) for s in outputs},
                  "Ranked replay differs from the direct projection")
    check.require(inputs == {p.name: check.digest(p) for p in paths}, "Changed projection inputs")
    with (folder / "original.tsv").open("x", encoding="utf-8", newline="\n") as stream:
        stream.write("cell\trank\tneighbor\tdistance\n")
        for p in range(graph.nnz):
            i, j = divmod(p, 8)
            col = other[i, j]
            stream.write(f"{ids[i]}\t{j+1}\t{ref_ids[col]}\t{float(distances[i,col])}\n")
    original = subprocess.run([*command, "--query-knn", "original.tsv", "--reference-embedding",
                               "fixed.tsv", "--epochs", "200", "--out", "original", "--no-config", "--no-log"],
                              cwd=folder, capture_output=True, text=True, timeout=180)
    check.require(original.returncode == 0, original.stderr[-800:])
    rows = check.read_table(folder / "original" / "neighbors.tsv", check.NEIGHBOR_HEADER)
    check.require(len(rows) == graph.nnz and all(
        r[:3] == [ids[graph.row[p]], str(1+p % 8), ref_ids[graph.col[p]]] for p, r in enumerate(rows)),
        "Original rank replay lost a reference")
    check.require(max(abs(float(r[4])-graph.data[p]) for p, r in enumerate(rows))
                  <= check.LIMITS["max_abs_weight"], "Incorrect original-order memberships")
    coords = check.read_table(folder / "original" / "results.tsv", ["obs_id", *axes])
    check.require([r[0] for r in coords] == ids, "Query order changed during rank replay")
    ordered = np.asarray([r[1:] for r in coords], dtype=np.float64)
    replay_error = float(np.max(np.abs(ordered-truth)))
    check.require(np.isfinite(ordered).all(), "Invalid original-order coordinates")
    check.require(inputs == {p.name: check.digest(p) for p in paths}, "Changed reference during replay")
    nearest = [np.argsort(pairwise_distances(y.astype(np.float64), ref.astype(np.float64)), axis=1)[:, :7]
               for y in (native, truth)]
    overlap = sum(len(set(a) & set(b)) for a, b in zip(*nearest, strict=True)) / (7*len(query))
    check.require(overlap >= check.LIMITS["min_native_vs_reference_overlap_at_7"], "Low anchor agreement")
    ordered_near = np.argsort(pairwise_distances(ordered, ref.astype(np.float64)), axis=1)[:, :7]
    ordered_overlap = sum(len(set(a) & set(b)) for a, b in zip(ordered_near, nearest[1], strict=True)) / (7*len(query))
    check.require(ordered_overlap >= check.LIMITS["min_native_vs_reference_overlap_at_7"], "Low replay agreement")
    return dict(tied_rank_differences=different, queries_with_different_sets=set_changes,
                original_rank_max_abs_coordinate=replay_error, original_rank_overlap_at_7=ordered_overlap,
                original_rank_output_sha256=check.digest(folder / "original" / "results.tsv"),
                status="PASS", source=URL, sha256=SHA, r=proc.stdout.strip(), pcs=19,
                split="Every fifth row (one-based) held out from UMAP. PCA already used the full example.",
                training=64, queries=16, ranked_edges=128, max_abs_weight=weight_error,
                max_abs_coordinate=float(np.max(np.abs(native-truth))),
                coordinate_rmse=float(np.sqrt(np.mean((native-truth)**2))), overlap_at_7=overlap,
                input_sha256=inputs, output_sha256=outputs, ranked_replay_byte_identical=True,
                fit_epochs=200, fit_seed=317, transform_seed=42, neighbors=8,
                source_revision=check.COMMIT, versions=check.PACKAGES)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "rscript", "data", "report"):
        ap.add_argument("--" + name, type=Path, required=True)
    args = ap.parse_args()
    for name in ("java", "jar", "rscript", "data"):
        setattr(args, name, getattr(args, name).resolve(strict=True))
    check.require(check.digest(args.data) == SHA, f"Restore the original test object from {URL}")
    files = [args.jar, Path(__file__), Path(check.__file__), args.data]
    before = [check.digest(p) for p in files]
    check.require(not args.report.exists(), "Choose a new report")
    with tempfile.TemporaryDirectory(prefix="projection-pbmc-") as target:
        result = run(args, Path(target).resolve())
    check.require([check.digest(p) for p in files] == before, "Source, JAR or example changed")
    result.update(jar_sha256=before[0], verifier_sha256=before[1], helper_sha256=before[2])
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. Held-out PBMC projection", result["max_abs_coordinate"], result["overlap_at_7"])


if __name__ == "__main__":
    try:
        main()
    except (ImportError, FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. {exc}. Restore the pinned runtime and input.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, AssertionError, RuntimeError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Review sources, inputs and the projection. Retry with a new report.", file=sys.stderr)
        sys.exit(2)
