#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the default Java layout and the source UMAT wrapper on a synthetic curved trajectory."""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from verify import SOURCE, SEED, Unavailable, check_matrix, require, rows, write


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "upstream", "out"):
        parser.add_argument("--" + key, required=True, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    java = shutil.which(args.java)
    if not java or not args.jar.is_file() or not args.upstream.is_file():
        raise Unavailable("Provide Java, the OmicsMatic JAR, and the pinned original Python file")
    raw = args.upstream.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == SOURCE, "Use the pinned original source")
    args.out.mkdir(parents=True)
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["MPLCONFIGDIR"] = str(args.out / "mpl")
    os.environ["NUMBA_CACHE_DIR"] = str(args.out / "numba")

    import numpy as np
    import anndata
    import scanpy as sc
    import scipy.sparse as sp
    from scipy.spatial.distance import pdist
    from scipy.stats import spearmanr

    # Only the two definitions in the checksum-verified script are needed.
    functions = [f for f in ast.parse(raw).body
                 if isinstance(f, ast.FunctionDef) and f.name in ("umat_neighbors", "umat")]
    require(len(functions) == 2, "Missing source definitions")
    scope = dict(np=np, sp=sp, sc=sc)
    exec(compile(ast.Module(body=functions, type_ignores=[]), args.upstream.name, "exec"), scope)
    rng = np.random.default_rng(SEED)
    order = ["A", "B", "C", "D", "E", "F"]
    n = 420
    t = rng.permutation(np.arange(n)) / n
    stages = np.asarray(order)[(t * len(order)).astype(int)]
    x = np.column_stack([np.sin(5*t), np.cos(5*t), 3*t, t*t, t**3, np.sin(6*t)])
    x += rng.normal(0, .04, x.shape)
    ids = [f"r{i}" for i in range(n)]
    dataset = anndata.AnnData(X=np.zeros((n, 1)))
    dataset.obs_names = ids
    dataset.obs["stage_id"] = stages
    dataset.obsm["X_pca"] = x
    # The source saves and restores an existing X_umap. Its absent-slot branch is undefined.
    prior = np.column_stack([t, 1-t])
    dataset.obsm["X_umap"] = prior.copy()
    output = scope["umat"](order, dataset, pcaType="X_pca", n_neighbors=100, n_pcs=6, rand=SEED)
    require(np.array_equal(output.obsm["X_umap"], prior), "Reference failed to restore X_umap")
    ref = output.obsm["X_umat"]
    write(args.out / "x.tsv", ["obs_id", *[f"PC{i+1}" for i in range(x.shape[1])]],
          ([name, *map(float, row)] for name, row in zip(ids, x)))
    write(args.out / "s.tsv", ["obs_id", "stage_id"], zip(ids, stages))
    (args.out / "order.txt").write_text("\n".join(order) + "\n", encoding="utf8", newline="\n")
    cmd = [java, "-jar", str(args.jar), "cell-embed", "--method", "umat", "--engine", "java",
           "--matrix", "x.tsv", "--stages", "s.tsv", "--stage-order", "order.txt",
           "--out", "fit", "--no-config", "--no-log"]
    proc = subprocess.run(cmd, cwd=args.out, timeout=300, stdin=subprocess.DEVNULL)
    if proc.returncode == 3:
        raise Unavailable("Restore the prerequisite reported by the Java command")
    proc.check_returncode()
    fit = args.out / "fit"
    edges, error = check_matrix(fit / "graph.tsv", ids, output.obsp["connectivities"].toarray(), "connectivities")
    positions = list(rows(fit / "results.tsv", ["obs_id", "UMAP1", "UMAP2"]))
    require([r[0] for r in positions] == ids, "Mismatched observation order")
    coords = np.asarray([r[1:] for r in positions], dtype=float)
    require(ref.shape == coords.shape == (n, 2) and np.isfinite(ref).all() and np.isfinite(coords).all(),
            "Both layouts must contain finite coordinates")
    # Distance correlations do not depend on origin, orientation or overall scale.
    correlation = float(spearmanr(pdist(ref), pdist(coords)).statistic)
    require(np.isfinite(correlation), "Degenerate distance comparison")
    result = dict(observations=n, edges=edges, max_abs_weight_error=error, seed=SEED,
                  reference_umat_restored_prior_map=True, distance_pairs=n*(n-1)//2,
                  pairwise_distance_spearman=correlation, synthetic=True,
                  scope="Descriptive comparison of default layouts. Coordinates are not interchangeable.")
    with (args.out / "layout.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print(result)


if __name__ == "__main__":
    try:
        main()
    except (ImportError, Unavailable) as exc:
        print(f"SKIP3. {exc}. Restore the reference environment and retry with a new --out.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check the inputs and use a new --out.", file=sys.stderr)
        sys.exit(2)
