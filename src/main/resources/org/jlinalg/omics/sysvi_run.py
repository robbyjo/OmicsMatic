"""Train and apply the installed scvi.external.SysVI on normalized AnnData."""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
import traceback
from importlib.metadata import version
from pathlib import Path


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=["fit", "embed"])
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--model", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--batch-key")
    p.add_argument("--layer")
    p.add_argument("--hvg-key")
    p.add_argument("--categorical-covariates", type=names, default=[])
    p.add_argument("--continuous-covariates", type=names, default=[])
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--batch-size", type=int, default=128)
    p.add_argument("--latent-dim", type=int, default=15)
    p.add_argument("--hidden", type=int, default=256)
    p.add_argument("--layers", type=int, default=2)
    p.add_argument("--dropout", type=float, default=0.1)
    p.add_argument("--cycle-weight", type=float, default=2.0)
    p.add_argument("--prior", choices=["vamp", "standard_normal"], default="vamp")
    p.add_argument("--prior-components", type=int, default=5)
    p.add_argument("--pseudoinput-indices", type=names)
    p.add_argument("--weight-batches", choices=["true", "false"], default="false")
    p.add_argument("--train-size", type=float, default=0.9)
    p.add_argument("--validation-every", type=int, default=1)
    p.add_argument("--accelerator", choices=["cpu", "gpu"], default="cpu")
    p.add_argument("--threads", type=int, default=1)
    return p.parse_args()


def names(text):
    parts = [s.strip() for s in text.split(",")]
    if any(not s for s in parts):
        raise argparse.ArgumentTypeError("Supply comma-separated values without empty entries")
    return parts


def write_json(path, value):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def ids(values, role):
    if not values.is_unique or any(not v or any(c in v for c in "\t\r\n") for v in values):
        raise ValueError(f"Supply distinct nonempty {role} identifiers without tabs or line breaks")


def read_expression(path, config, features=None):
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy import sparse

    data = ad.read_h5ad(path)
    ids(data.obs_names, "cell")
    ids(data.var_names, "gene")
    axes = [config["batch_key"], *config["categorical_covariates"], *config["continuous_covariates"]]
    if len(set(axes)) != len(axes) or any(k not in data.obs for k in axes):
        raise ValueError("Check --batch-key and covariate names: each must identify a distinct observation column")
    obs = data.obs[axes].copy()
    if obs.isna().any().any():
        raise ValueError("Correct missing batch or covariate observations before SysVI inference")
    for key in config["continuous_covariates"]:
        if not np.isfinite(pd.to_numeric(obs[key]).to_numpy(dtype=float)).all():
            raise ValueError(f"Nonfinite continuous covariate {key}")
        obs[key] = pd.to_numeric(obs[key])
    hvg = config["hvg_key"]
    if features is None and hvg:
        if hvg not in data.var:
            raise ValueError(f"Missing highly-variable gene column {hvg}")
        mask = data.var[hvg]
        if mask.isna().any() or not mask.isin([0, 1]).all():
            raise ValueError(f"Use a boolean or 0/1 highly-variable gene mask in {hvg}")
        features = list(data.var_names[mask.to_numpy(dtype=bool)])
    if features is not None:
        if not features or not pd.Index(features).isin(data.var_names).all():
            raise ValueError("Input lacks selected model genes. Supply expression for every training feature")
        data = data[:, features]
    if data.n_vars == 0 or data.n_obs == 0:
        raise ValueError("The selected expression matrix must contain genes and cells")
    layer = config["layer"]
    if layer and layer not in data.layers:
        raise ValueError(f"Missing normalized expression layer {layer}")
    x = data.layers[layer] if layer else data.X
    if x is None or not np.isfinite(x.data if sparse.issparse(x) else x).all():
        raise ValueError("Supply finite normalized expression in X or the selected layer")
    # Retain only the matrix and metadata actually registered with SysVI.
    result = ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=data.var_names.copy()))
    if layer:
        result.layers[layer] = result.X
    return result


def fit(args, release, versions):
    import numpy as np
    import scvi
    from scvi.external import SysVI

    config = dict(batch_key=args.batch_key, categorical_covariates=args.categorical_covariates,
                  continuous_covariates=args.continuous_covariates, hvg_key=args.hvg_key, layer=args.layer)
    data = read_expression(args.input, config)
    if data.obs[args.batch_key].nunique() < 2:
        raise ValueError("Use at least two observed systems for SysVI training")
    if min(args.epochs, args.batch_size, args.latent_dim, args.hidden, args.layers, args.prior_components, args.validation_every) < 1:
        raise ValueError("Epochs, dimensions, components, batch size and validation frequency must be positive")
    if not (0 < args.train_size <= 1 and 0 <= args.dropout < 1 and math.isfinite(args.cycle_weight) and args.cycle_weight >= 0):
        raise ValueError("Check --train-size (0,1], --dropout [0,1) and nonnegative finite --cycle-weight")
    scvi.settings.seed = args.seed
    SysVI.setup_anndata(data, layer=args.layer, batch_key=args.batch_key,
                        categorical_covariate_keys=args.categorical_covariates or None,
                        continuous_covariate_keys=args.continuous_covariates or None,
                        weight_batches=args.weight_batches == "true")
    network = dict(prior=args.prior, n_prior_components=args.prior_components, n_latent=args.latent_dim,
                   n_hidden=args.hidden, n_layers=args.layers, dropout_rate=args.dropout)
    if args.pseudoinput_indices is not None:
        indices = np.array([int(i) for i in args.pseudoinput_indices], dtype=np.int64)
        if args.prior != "vamp" or len(indices) != args.prior_components or (indices < 0).any() or (indices >= data.n_obs).any():
            raise ValueError("For the VampPrior give one zero-based, in-range cell index per prior component")
        network["pseudoinputs_data_indices"] = indices
    try:
        model = SysVI(data, **network)
    except IndexError as ex:
        raise ValueError("SysVI pseudoinput initialization failed. For release 1.3.0, supply explicit --pseudoinput-indices within the cell count") from ex
    train = dict(max_epochs=args.epochs, batch_size=args.batch_size, accelerator=args.accelerator, devices=1,
                 train_size=args.train_size, validation_size=None, shuffle_set_split=True, early_stopping=False,
                 plan_kwargs={"z_distance_cycle_weight": args.cycle_weight}, check_val_every_n_epoch=args.validation_every,
                 enable_progress_bar=False, enable_model_summary=False, enable_checkpointing=False)
    model.train(**train, default_root_dir=str(Path.cwd()))
    latent = model.get_latent_representation(give_mean=True, batch_size=args.batch_size)
    save = args.out / "model"
    model.save(str(save), overwrite=False, save_anndata=False)
    features = list(data.var_names)
    (save / "features.tsv").write_text("\n".join(features) + "\n", encoding="utf-8")
    config.update(scvi_tools=release, fit_cell_ids_sha256=hashlib.sha256("\n".join(data.obs_names).encode()).hexdigest())
    write_json(save / "sysvi.json", config)
    history = {}
    with (args.out / "history.tsv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "epoch", "value"])
        for key, frame in sorted(model.history.items()):
            values = frame.to_numpy(dtype=float)
            if values.shape[1] != 1 or not np.isfinite(values).all():
                raise ValueError(f"Training metric {key} is nonfinite or has unexpected shape; inspect sysvi.log and the input")
            for epoch, val in zip(frame.index, values[:, 0]):
                writer.writerow([key, int(epoch), repr(float(val))])
            history[key] = len(frame)
    try:
        from sysvi_export import export_encoder
        export_encoder(model, args.out / "encoder.h5")
        exported = True
    except Exception as ex:
        (args.out / "encoder.h5").unlink(missing_ok=True)
        with Path("warnings.txt").open("a", encoding="utf-8") as f:
            f.write(f"Native encoder export skipped: {type(ex).__name__}: {ex}. Use sysvi embed with the saved upstream model.\n")
        exported = False
    meta = dict(network={k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in network.items()},
                train_parameters=train, setup=config, history_rows=history, native_encoder_exported=exported,
                actual_train_cells=len(model.train_indices), actual_validation_cells=len(model.validation_indices))
    return data, latent, meta


def embed(args, release):
    import numpy as np
    import scvi
    from scvi.external import SysVI

    config = json.loads((args.model / "sysvi.json").read_text(encoding="utf-8"))
    if config["scvi_tools"] != release:
        raise Unavailable(f"Use the scvi-tools {config['scvi_tools']} Python environment that wrote the fitted model")
    features = (args.model / "features.tsv").read_text(encoding="utf-8").splitlines()
    data = read_expression(args.input, config, features)
    reference = read_expression(args.reference, config, features) if args.reference else data
    if args.reference and hashlib.sha256("\n".join(reference.obs_names).encode()).hexdigest() != config["fit_cell_ids_sha256"]:
        raise ValueError("Supply the original fitting cohort in original row order for --reference")
    scvi.settings.seed = args.seed
    try:
        model = SysVI.load(str(args.model), adata=reference, accelerator=args.accelerator, device=0 if args.accelerator == "gpu" else "auto")
        latent = model.get_latent_representation(adata=data if args.reference else None, give_mean=True, batch_size=args.batch_size)
    except (ValueError, KeyError, IndexError, RuntimeError) as ex:
        raise ValueError(f"Original SysVI load/inference failed: {ex}. Check trained batch/covariate levels and supply --reference with the original training H5AD for a different cohort") from ex
    return data, latent, dict(reference_supplied=bool(args.reference), setup=config)


class Unavailable(Exception):
    pass


def main():
    args = arguments()
    try:
        import numpy as np
        import pandas as pd
        import torch
        import scvi
        from scvi.external import SysVI
    except (ImportError, OSError, AttributeError) as ex:
        raise Unavailable(f"Install scvi-tools with scvi.external.SysVI and compatible PyTorch/AnnData dependencies in the --python environment. {ex}") from ex
    if args.accelerator == "gpu" and not torch.cuda.is_available():
        raise Unavailable("Requested CUDA GPU is unavailable in this Python environment. Supply a CUDA-enabled runtime or select --accelerator cpu")
    if args.threads < 1 or not 0 <= args.seed <= 2**32-1 or args.batch_size < 1:
        raise ValueError("Supply a positive thread count, positive batch size and seed in [0, 2^32-1]")
    torch.set_num_threads(args.threads)
    versions = {pkg: version(pkg) for pkg in ("scvi-tools", "torch", "anndata", "numpy", "pandas", "lightning")}
    if args.operation == "fit":
        data, latent, details = fit(args, versions["scvi-tools"], versions)
    else:
        data, latent, details = embed(args, versions["scvi-tools"])
    if latent.ndim != 2 or latent.shape[0] != data.n_obs or latent.shape[1] == 0 or not np.isfinite(latent).all():
        raise ValueError("Original SysVI returned an incomplete or nonfinite latent representation")
    frame = pd.DataFrame(latent, index=data.obs_names, columns=[f"latent_{k+1}" for k in range(latent.shape[1])])
    frame.to_csv(args.out / "latent.tsv", sep="\t", index_label="cell", float_format="%.9g")
    report = dict(operation=args.operation, method="scvi.external.SysVI", versions=versions, rows=data.n_obs,
                  genes=data.n_vars, latent_dimensions=latent.shape[1], seed=args.seed, threads=args.threads,
                  accelerator=args.accelerator, latent_estimator="posterior mean", **details)
    write_json(args.out / "run.json", report)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        traceback.print_exc()
        Path("diagnostic.txt").write_text(f"{type(exc).__name__}: {exc}", encoding="utf-8")
        sys.exit(3 if isinstance(exc, Unavailable) else 2)
