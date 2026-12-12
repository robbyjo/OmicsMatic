"""Verify original and packaged SysVI posteriors in the published pancreas benchmark."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


def latent_table(path, ids):
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        header = next(rows)
        collected = list(rows)
    if header != ["cell", *[f"latent_{i}" for i in range(1, 16)]] or [r[0] for r in collected] != ids:
        raise ValueError(f"Unexpected cell order or latent dimensions in {path}")
    x = np.asarray([r[1:] for r in collected], dtype=np.float64)
    if not np.isfinite(x).all():
        raise ValueError(f"Nonfinite means in {path}")
    return x


def difference(x, y):
    delta = np.abs(x - y)
    return dict(fields=delta.size, maximum=float(delta.max()), mean=float(delta.mean()),
                root_mean_square=float(np.sqrt(np.mean(delta ** 2))))


def history_comparison(direct_path, packaged_path, checkpoint_history):
    original = json.loads(direct_path.read_text())
    packaged = {}
    with packaged_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            values = packaged.setdefault(row["metric"], {})
            epoch = int(row["epoch"])
            if epoch in values:
                raise ValueError(f"Duplicate history row for {row['metric']} epoch {epoch}")
            values[epoch] = float(row["value"])
    if set(packaged) != set(original) or set(packaged) != set(checkpoint_history):
        raise ValueError("The two training histories cover different metrics")
    checks = {}
    for key, values in original.items():
        metrics = packaged[key]
        if len(values) != len(metrics):
            raise ValueError(f"Different history lengths for {key}")
        x = np.asarray(values, dtype=float)
        frame = checkpoint_history[key]
        epochs = [int(epoch) for epoch in frame.index]
        if sorted(metrics) != epochs or not np.array_equal(x, frame.iloc[:, 0].to_numpy(dtype=float)):
            raise ValueError(f"The original checkpoint and recorded epoch keys or values differ for {key}")
        y = np.asarray([metrics[k] for k in epochs], dtype=float)
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError(f"Nonfinite loss history for {key}")
        checks[key] = difference(x, y)
        checks[key]["matched_within_tolerance"] = bool(np.allclose(x, y, rtol=2e-5, atol=2e-4))
    return checks


def neighbors(x, system, labels):
    n_neighbors = 15
    search = NearestNeighbors(n_neighbors=n_neighbors + 1, algorithm="brute", n_jobs=1).fit(x)
    same_label = cross_system = both = comparisons = 0
    for start in range(0, len(x), 256):
        indexes = search.kneighbors(x[start:start+256], return_distance=False)
        for i, matched in enumerate(indexes, start):
            others = matched[matched != i][:n_neighbors]
            if len(others) != n_neighbors:
                raise ValueError("Could not identify 15 distinct neighbors")
            known = (labels[others] != "") & (labels[i] != "")
            same = labels[others] == labels[i]
            cross = system[others] != system[i]
            same_label += int((known & same).sum())
            cross_system += int((known & cross).sum())
            both += int((known & cross & same).sum())
            comparisons += int(known.sum())
    if not comparisons:
        raise ValueError("No annotated cell pairs")
    return dict(k=n_neighbors, annotated_directed_neighbor_pairs=comparisons,
                same_cell_type_fraction=same_label/comparisons, cross_system_fraction=cross_system/comparisons,
                same_cell_type_and_cross_system_fraction=both/comparisons)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "direct", "fit", "restored", "encoded", "jar", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    data = ad.read_h5ad(args.input)
    ids = list(data.obs_names.astype(str))
    original = np.load(args.direct / "latent.npy", allow_pickle=False)
    if (args.direct / "cells.txt").read_text().splitlines() != ids or original.shape != (len(ids), 15):
        raise ValueError("Original cell ordering or model dimensions differ")
    fit = latent_table(args.fit / "latent.tsv", ids)
    reloaded = latent_table(args.restored / "latent.tsv", ids)
    encoded = latent_table(args.encoded / "latent.tsv", ids)
    checks = dict(independent_fit=difference(original, fit), restored_model=difference(fit, reloaded),
                  native_java_encoder=difference(fit, encoded))
    for k, test in checks.items():
        if not np.isfinite(test["maximum"]) or test["maximum"] > 2e-4:
            raise ValueError(f"{k} differs by {test['maximum']} across {test['fields']} fields")
    exp = data.X.toarray() if hasattr(data.X, "toarray") else np.asarray(data.X)
    pca = PCA(n_components=15, svd_solver="randomized", random_state=0).fit_transform(exp)
    system = np.asarray(data.obs["system"].astype(str))
    labels = np.asarray(data.obs["cell_type_eval"].astype("string").fillna(""), dtype=str)
    source_hash = hashlib.sha256(args.input.read_bytes()).hexdigest()
    fit_run = json.loads((args.fit / "run.json").read_text())
    summary = json.loads((args.direct / "summary.json").read_text())
    if source_hash != summary["source_sha256"] or fit_run["rows"] != len(ids):
        raise ValueError("Benchmark source digest or cell count differs between fits")
    from scvi.external import SysVI
    direct_model = SysVI.load(args.direct / "model", adata=data, accelerator="cpu", device="auto")
    histories = history_comparison(args.direct / "history.json", args.fit / "history.tsv", direct_model.history)
    report = dict(dataset="SysVI public mouse-human pancreas tutorial", jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                  history_comparisons=histories, history_relative_tolerance=2e-5, history_absolute_tolerance=2e-4,
                  train_cells=fit_run["actual_train_cells"],
                  validation_cells=fit_run["actual_validation_cells"], annotated_cells=int(np.count_nonzero(labels != "")),
                  direct=summary, comparisons=checks,
                  absolute_tolerance=2e-4, neighbor_comparison=dict(normalized_expression_pca=neighbors(pca, system, labels),
                                                                  fitted_posterior_mean=neighbors(fit, system, labels)))
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    if not all(item["matched_within_tolerance"] for item in histories.values()):
        raise ValueError("Training histories differ outside tolerance. Inspect the recorded differences in the comparison.")


if __name__ == "__main__":
    main()
