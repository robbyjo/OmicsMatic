"""Validate original and Java SysVI posterior means against independent P062 fits."""
import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

CASES = {"glut5": ("glutamatergic", 5), "all100": ("all-types", 100), "glut30": ("glutamatergic", 30)}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_latents(path, ids):
    frame = pd.read_csv(path, sep="\t", index_col="cell")
    if not frame.index.equals(ids) or list(frame.columns) != [f"latent_{i}" for i in range(1, 16)]:
        raise ValueError(f"Cell or coordinate identifiers differ at {path}")
    x = frame.to_numpy(float)
    if not np.isfinite(x).all():
        raise ValueError(f"Nonfinite latent mean in {path}")
    return x


def compare(x, y, limit, label):
    if x.shape != y.shape:
        raise ValueError(f"{label} shape differs")
    e = np.abs(x.astype(float) - y)
    maximum = float(np.max(e))
    if maximum > limit or not np.isfinite(e).all():
        raise ValueError(f"{label}: maximum absolute error {maximum} exceeds {limit}")
    return dict(coordinates=int(e.size), rmse=float(np.sqrt(np.mean(e**2))), max_abs=maximum, tolerance=limit)


def neighborhood(embedding, obs, k=15):
    knn = NearestNeighbors(n_neighbors=k+1, algorithm="brute", n_jobs=1).fit(embedding)
    nn = knn.kneighbors(embedding, return_distance=False)
    neighbors = np.array([row[row != i][:k] for i,row in enumerate(nn)])
    if neighbors.shape != (len(obs), k):
        raise ValueError("Incomplete nearest-neighbor set")
    result = {}
    for field in ["library", "condition"]:
        labels = obs[field].to_numpy()
        score = (labels[neighbors] == labels[:, None]).mean(axis=1)
        counts = obs[field].value_counts().to_numpy()
        baseline = sum(counts*(counts-1))/(len(labels)*(len(labels)-1))
        result[field] = dict(mean_same_label=float(np.mean(score)), random_neighbor_expectation=float(baseline))
    return result


def balanced_heldout(data, n):
    held = data.obs[~data.obs["training"].to_numpy()]
    roi = []
    for _, group in held.groupby("library", observed=True, sort=True):
        order = sorted(group.index, key=lambda v: hashlib.sha256(("eval:"+v).encode()).digest())
        if len(order) < n:
            raise ValueError("Insufficient held-out rows for balanced descriptive comparisons")
        roi.extend(order[:n])
    return np.sort(data.obs_names.get_indexer(roi))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["prepared", "direct", "packaged", "jar", "out"]:
        p.add_argument("--"+name, type=Path, required=True)
    a = p.parse_args()
    output = {"paper":"P062", "data_source":"GSE292137", "jar_sha256":sha(a.jar),
              "paper_reported_model_and_latent_coordinates":"Unavailable in the examined paper and GEO deposit",
              "cases":{}}
    for name, (scope, epochs) in CASES.items():
        direct = a.direct / name / "fit"
        product = a.packaged / name
        training = ad.read_h5ad(a.prepared / f"{scope}-train.h5ad", backed="r")
        full = ad.read_h5ad(a.prepared / f"{scope}-all.h5ad", backed="r")
        for step in ["fit", "embedded", "encoded"]:
            status = json.loads((product / step / "analysis-status.json").read_bytes())
            if status.get("status") != "completed" or status.get("exit_code") != 0:
                raise ValueError(f"Inspect study warnings/errors for {name} {step}")
        report = json.loads((product / "fit/run.json").read_bytes())
        independent = json.loads((direct / "direct.json").read_bytes())
        if (report["actual_train_cells"] != independent["train_split_cells"]
                or report["actual_validation_cells"] != independent["validation_split_cells"]):
            raise ValueError("Upstream and packaged training/validation splits disagree")
        fitted = np.load(direct / "train-mean.npy")
        complete = np.load(direct / "full-mean.npy")
        if complete.shape != (full.n_obs,15) or fitted.shape != (training.n_obs,15):
            raise ValueError("Incomplete original reference")
        if not report["native_encoder_exported"] or report["train_parameters"]["max_epochs"] != epochs:
            raise ValueError("The requested model configuration was not fitted")
        pyfit = read_latents(product / "fit/latent.tsv", training.obs_names)
        pyembed = read_latents(product / "embedded/latent.tsv", full.obs_names)
        jembed = read_latents(product / "encoded/latent.tsv", full.obs_names)
        vi = full.obs_names.get_indexer(training.obs_names)
        if (vi < 0).any() or len(set(vi)) != training.n_obs:
            raise ValueError("Training cohort absent from full matrix")
        held_mask = ~full.obs_names.isin(training.obs_names)
        results = dict(method="scvi.external.SysVI", fit=compare(pyfit, fitted, 1e-5, "independent fit"),
                       saved_embed=compare(pyembed,complete,1e-5,"independent full-cohort embedding"),
                       native_all=compare(jembed,complete,1e-4,"native posterior mean"),
                       native_training=compare(jembed[vi], fitted, 1e-4, "native training cells"),
                       native_heldout=compare(jembed[held_mask],complete[held_mask],1e-4,"native held-out cells"))
        histories = [pd.read_csv(path, sep="\t").sort_values(["metric","epoch"]).reset_index(drop=True)
                     for path in [direct/"history.tsv",product/"fit/history.tsv"]]
        if not histories[0][["metric","epoch"]].equals(histories[1][["metric","epoch"]]):
            raise ValueError("Different per-epoch metric axes")
        results["history"] = compare(histories[0].value.to_numpy(),histories[1].value.to_numpy(),1e-5,"training history")
        losses = {}
        for metric, group in histories[1].groupby("metric"):
            losses[metric] = dict(epochs_reported=len(group), last=float(group.iloc[-1].value),
                                  minimum=float(group.value.min()), epoch_at_minimum=int(group.loc[group.value.idxmin(),"epoch"]))
        recon = histories[1][histories[1].metric.isin(["reconstruction_loss_train", "reconstruction_loss_validation"])]
        paired = recon.pivot(index="epoch", columns="metric", values="value").sort_index()
        if len(paired) != epochs or paired.isna().to_numpy().any():
            raise ValueError("Expected paired reconstruction loss for every epoch")
        difference = (paired["reconstruction_loss_train"] - paired["reconstruction_loss_validation"]).abs()
        best = int(difference.idxmin())
        results["reconstruction_gap"] = dict(
            epochs_compared=len(paired), epoch_at_minimum_one_based=best+1, minimum_absolute_gap=float(difference.loc[best]),
            train_at_minimum=float(paired.loc[best, "reconstruction_loss_train"]),
            validation_at_minimum=float(paired.loc[best, "reconstruction_loss_validation"]),
            final_absolute_gap=float(difference.iloc[-1]))
        eval_idx = balanced_heldout(full, 256 if scope == "all-types" else 128)
        obs = full.obs.iloc[eval_idx]
        x = full.X[eval_idx,:]
        pca = PCA(n_components=15, svd_solver="randomized", random_state=17).fit_transform(x)
        results.update(model=dict(epochs=epochs, training_input=training.n_obs, full_cohort=full.n_obs, genes=training.n_vars,
                                  fitted_cells=report["actual_train_cells"], validation_cells=report["actual_validation_cells"],
                                  heldout=int(held_mask.sum()), versions=report["versions"]),
                       epoch_metrics=losses,
                       descriptive_neighbors=dict(cells=len(obs),neighbors=15,selection="Independently hashed, balanced held-out nuclei per library",
                                                  pca=neighborhood(pca,obs),sysvi=neighborhood(jembed[eval_idx],obs)))
        output["cases"][name] = results
        full.file.close()
        training.file.close()
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(output, f, allow_nan=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
