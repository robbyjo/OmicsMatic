"""Compare packaged H5AD SysVI training, model restore and held-out inference with upstream calls."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch
from scvi.external import SysVI


def fixture(out):
    rng = np.random.default_rng(123)
    n = 64
    obs = pd.DataFrame({"system": pd.Categorical([f"s{i % 2}" for i in range(n)]),
                        "sex": pd.Categorical(["a" if i < 32 else "b" for i in range(n)]),
                        "age": np.linspace(-1, 1, n)}, index=[f"cell{i:03d}" for i in range(n)])
    var = pd.DataFrame({"hvg": [i % 3 != 2 for i in range(12)]}, index=[f"g{i}" for i in range(12)])
    x = rng.normal(size=(n, 12)).astype("float32")
    a = ad.AnnData(np.zeros_like(x), obs=obs, var=var)
    a.layers["residuals"] = x
    a.write_h5ad(out / "reference.h5ad")
    query = a[:14, ::-1].copy()
    query.obs_names = [f"query{i:03d}" for i in range(query.n_obs)]
    query.write_h5ad(out / "query.h5ad")
    return a, query


def reference_data(a, features):
    subset = a[:, features].copy()
    # The caller chooses a named layer, and the fit used an ordered gene mask.
    subset.X = subset.layers["residuals"]
    subset.layers["residuals"] = subset.X
    return subset


def check_table(path, ids, target):
    table = pd.read_csv(path, sep="\t", index_col=0)
    if list(table.index) != list(ids) or list(table.columns) != [f"latent_{i+1}" for i in range(target.shape[1])]:
        raise ValueError(f"Latent IDs or dimensions differ in {path}")
    diff = float(np.max(np.abs(table.to_numpy() - target)))
    if not np.isfinite(diff) or diff > 1e-6:
        raise ValueError(f"Original and packaged posterior means differ: {diff}")
    return diff


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    a, query = fixture(root)
    jar = args.jar.resolve()

    def run(name, op, options, expected=0):
        dest = root / name
        cmd = [args.java, "-jar", str(jar), "sysvi", op, "--out", str(dest), "--python", sys.executable, *map(str, options), "--no-config", "--no-log"]
        result = subprocess.run(cmd, text=True, capture_output=True)
        if result.returncode != expected:
            raise ValueError(f"{name} exit {result.returncode}: {result.stderr[-800:]}")
        if expected:
            warning = (dest / "WARNINGS.md").read_text()
            if f"{'SKIP' if expected == 3 else 'FAIL'}{expected}" not in warning or (dest / "latent.tsv").exists():
                raise ValueError(f"{name}: unsuccessful output or recovery diagnostic differs")
        return dest

    case = run("fit","fit",["--input",root/"reference.h5ad","--batch-key","system","--categorical-covariates","sex",
            "--continuous-covariates","age","--layer","residuals","--hvg-key","hvg","--epochs","2","--seed","0","--threads","1",
            "--batch-size","16","--hidden","16","--layers","1","--latent-dim","3","--cycle-weight","5"])
    ref = root / "reference.h5ad"
    reload_case = run("reload","embed",["--input",ref,"--model",case/"model","--batch-size","16"])
    query_case = run("query","embed",["--input",root/"query.h5ad","--model",case/"model","--reference",ref,"--batch-size","16"])
    run("missing-input","fit",["--input",root/"absent.h5ad","--batch-key","system"],3)
    run("bad-column","fit",["--input",ref,"--batch-key","absent"],2)
    run("bad-indices","fit",["--input",ref,"--batch-key","system","--prior-components","2","--pseudoinput-indices","0,99"],2)
    run("missing-checkpoint","embed",["--input",ref,"--model",root/"absent"],3)
    unknown = query.copy()
    unknown.obs["system"] = pd.Categorical(["new-system"] * unknown.n_obs)
    unknown.write_h5ad(root / "unseen-category.h5ad")
    run("unseen-category", "embed", [
        "--input", root / "unseen-category.h5ad", "--model", case / "model", "--reference", ref
    ], 2)
    query[:, query.var_names != "g0"].copy().write_h5ad(root / "missing-feature.h5ad")
    run("missing-feature", "embed", [
        "--input", root / "missing-feature.h5ad", "--model", case / "model", "--reference", ref
    ], 2)
    # The direct API comparison uses the same model choices and scheduler controls.
    os.environ.setdefault("MPLCONFIGDIR",str(root/"mpl"))
    torch.set_num_threads(1)
    scvi.settings.seed = 0
    features = list(a.var_names[a.var["hvg"]])
    data = reference_data(a, features)
    SysVI.setup_anndata(data,batch_key="system",categorical_covariate_keys=["sex"],continuous_covariate_keys=["age"],
                        layer="residuals",weight_batches=False)
    model = SysVI(data,prior="vamp",n_prior_components=5,n_latent=3,n_hidden=16,n_layers=1,dropout_rate=0.1)
    model.train(max_epochs=2,batch_size=16,accelerator="cpu",devices=1,train_size=0.9,validation_size=None,
                shuffle_set_split=True,early_stopping=False,plan_kwargs={"z_distance_cycle_weight":5.0},check_val_every_n_epoch=1,
                enable_progress_bar=False,enable_model_summary=False,enable_checkpointing=False,default_root_dir=str(root/"direct"))
    expected = model.get_latent_representation(give_mean=True,batch_size=16)
    direct_query = model.get_latent_representation(adata=reference_data(query,features),give_mean=True,batch_size=16)
    diff = {"fit_vs_direct":check_table(case/"latent.tsv",a.obs_names,expected),
            "reload_vs_direct":check_table(reload_case/"latent.tsv",a.obs_names,expected),
            "query_vs_direct":check_table(query_case/"latent.tsv",query.obs_names,direct_query)}
    report = json.loads((case/"run.json").read_text())
    assert report["genes"] == 8 and report["rows"] == 64 and report["latent_dimensions"] == 3
    assert report["native_encoder_exported"] and report["history_rows"] and (case/"encoder.h5").stat().st_size > 0
    record = dict(jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(), provider=version("scvi-tools"), versions=report["versions"],
                  seed=0, training_epochs=2, training_rows=64, hvg_count=8, query_rows=14, latent_dimensions=3,
                  fit_fields=192, restored_fields=192, query_fields=42, max_abs_error=diff, absolute_tolerance=1e-6,
                  exported_encoder_verified=True, negative_controls={"missing-input":3,"bad-column":2,"bad-indices":2,"missing-checkpoint":3,
                      "unseen-category":2,"missing-feature":2})
    (root/"aggregate.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record))


if __name__ == "__main__":
    main()
