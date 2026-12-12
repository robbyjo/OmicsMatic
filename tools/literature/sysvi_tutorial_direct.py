"""Train the original SysVI model on the full published pancreas tutorial matrix."""
import argparse
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import time
import tempfile

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    import anndata as ad
    import numpy as np
    import torch
    import scvi
    from scvi.external import SysVI
    if md.version("scvi-tools") != "1.3.0":
        raise ValueError("Use the documented scvi-tools 1.3.0 environment")
    torch.set_num_threads(args.threads)
    scvi.settings.seed = 0
    data = ad.read_h5ad(args.input)
    if data.shape != (10000, 1768) or not data.obs_names.is_unique:
        raise ValueError("Unexpected published input dimensions or cell identifiers")
    SysVI.setup_anndata(data, batch_key="system", categorical_covariate_keys=["batch"])
    model = SysVI(data, prior="vamp", n_prior_components=5, n_hidden=256, n_latent=15, n_layers=2)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(dir=args.out) as log_dir:
        model.train(max_epochs=200, accelerator="cpu", devices=1, batch_size=128,
                    train_size=0.9, validation_size=None, shuffle_set_split=True, early_stopping=False,
                    check_val_every_n_epoch=1, enable_progress_bar=False, enable_model_summary=False,
                    enable_checkpointing=False, default_root_dir=log_dir,
                    plan_kwargs={"z_distance_cycle_weight": 5.0})
    elapsed = time.monotonic() - start
    z = model.get_latent_representation(adata=data, give_mean=True, batch_size=128)
    if z.shape != (data.n_obs, 15) or not np.isfinite(z).all():
        raise ValueError("Invalid original SysVI latent means")
    model.save(args.out / "model", save_anndata=False)
    np.save(args.out / "latent.npy", z)
    (args.out / "cells.txt").write_text("\n".join(data.obs_names.astype(str)) + "\n", encoding="utf-8")
    check = SysVI.load(args.out / "model", adata=data, accelerator="cpu", device="auto")
    reloaded = check.get_latent_representation(adata=data, give_mean=True, batch_size=128)
    difference = float(np.max(np.abs(z - reloaded)))
    if difference > 2e-5:
        raise ValueError(f"Original trained and reloaded means differ by {difference}")
    histories = {k: v.iloc[:, 0].astype(float).to_list() for k, v in model.history.items() if hasattr(v, "iloc") and len(v)}
    for k in ("reconstruction_loss_train", "kl_local_train", "cycle_loss_train"):
        if k not in histories or len(histories[k]) != 200:
            raise ValueError(f"Did not record 200 epochs of {k}")
    (args.out / "history.json").write_text(json.dumps(histories, allow_nan=False) + "\n")
    result = dict(versions={k: md.version(k) for k in ("scvi-tools","torch","anndata","lightning","numpy")},
                  source_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(), rows=data.n_obs, genes=data.n_vars,
                  latent_dimensions=z.shape[1], seed=0, epochs=200, cycle_weight=5.0, prior="vamp", threads=args.threads,
                  batches=int(data.obs["batch"].nunique()), systems=int(data.obs["system"].nunique()),
                  elapsed_seconds=elapsed, reload_max_absolute_difference=difference,
                  cell_order_sha256=hashlib.sha256((args.out / "cells.txt").read_bytes()).hexdigest(),
                  row_counts_by_system={str(k): int(v) for k,v in data.obs["system"].value_counts().items()})
    (args.out / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)

if __name__ == "__main__":
    main()
