"""Fit P062 qualifications using the upstream SysVI API and evaluate held-out nuclei."""
import argparse
import json
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch
from scvi.external import SysVI


SEED = 17
CASES = {"all100": ("all-types", 100), "glut5": ("glutamatergic", 5), "glut30": ("glutamatergic", 30)}


def public_case(name):
    scope, epochs = CASES[name]
    return scope, epochs


def pseudoinputs(cells):
    # Five equally spaced positions cover the complete deterministic training roster.
    return np.linspace(0, cells - 1, num=5, dtype=np.int64)


def load(path):
    source = ad.read_h5ad(path)
    x = source.X.astype(np.float32)
    data = ad.AnnData(x, obs=source.obs[["library"]].copy(), var=pd.DataFrame(index=source.var_names.copy()))
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepared", type=Path, required=True)
    p.add_argument("--case", choices=CASES, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    scope, epochs = public_case(a.case)
    torch.set_num_threads(a.threads)
    train = load(a.prepared / f"{scope}-train.h5ad")
    start = time.monotonic()
    scvi.settings.seed = SEED
    SysVI.setup_anndata(train, batch_key="library")
    model = SysVI(train, prior="vamp", n_prior_components=5, pseudoinputs_data_indices=pseudoinputs(train.n_obs),
                  n_latent=15, n_hidden=256, n_layers=2, dropout_rate=0.1)
    with tempfile.TemporaryDirectory(dir=a.out) as logs:
        model.train(max_epochs=epochs, accelerator="cpu", devices=1, train_size=0.9, validation_size=None,
                    shuffle_set_split=True, batch_size=128, early_stopping=False, check_val_every_n_epoch=1,
                    enable_progress_bar=False, enable_checkpointing=False, enable_model_summary=False,
                    default_root_dir=logs, plan_kwargs={"z_distance_cycle_weight": 5.0})
    fit_seconds = time.monotonic() - start
    learned = model.get_latent_representation(give_mean=True, batch_size=128)
    np.save(a.out / "train-mean.npy", learned)
    model.save(a.out / "model", save_anndata=False)
    records = []
    for metric, frame in model.history.items():
        if not np.isfinite(frame.to_numpy(dtype=float)).all():
            raise ValueError(f"Nonfinite original training measure {metric}")
        for epoch, row in frame.iterrows():
            records.append([metric, int(epoch), float(row.iloc[0])])
    pd.DataFrame(records, columns=["metric", "epoch", "value"]).to_csv(a.out / "history.tsv", sep="\t", index=False)
    full = load(a.prepared / f"{scope}-all.h5ad")
    original = model.get_latent_representation(adata=full, give_mean=True, batch_size=128)
    if original.shape != (full.n_obs, 15) or not np.isfinite(original).all():
        raise ValueError("Upstream did not embed every evaluated nucleus")
    np.save(a.out / "full-mean.npy", original)
    result = dict(case=a.case, scanpy_input="Pearson residuals on pooled count totals", scvi_tools=scvi.__version__,
                  training_cells=train.n_obs, train_split_cells=len(model.train_indices),
                  validation_split_cells=len(model.validation_indices), full_evaluation_cells=full.n_obs,
                  features=train.n_vars, latent_dimensions=15, epochs=epochs, seed=SEED,
                  threads=a.threads, prior="vamp", pseudoinput_indices=pseudoinputs(train.n_obs).tolist(),
                  batch_size=128, cycle_weight=5.0, fit_seconds=fit_seconds)
    (a.out / "direct.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
