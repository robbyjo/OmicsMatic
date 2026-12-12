"""Train small authentic SysVI encoders and check Java posterior means on new cells."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from sysvi_encoder_compare import compare, digest


NETWORKS = {
    "embeddings": dict(embedded=True, inject=True, batch_norm=True, layer_norm=True, activation="ELU"),
    "onehot": dict(embedded=False, inject=False, batch_norm=False, layer_norm=True, activation="LeakyReLU"),
}


def prepare(root, exporter):
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scvi
    from scipy import sparse
    from scvi.external import SysVI
    import torch
    sys.path.insert(0, str(exporter.resolve().parent))
    from sysvi_export import export_encoder

    if scvi.__version__ != "1.3.0":
        raise ValueError("These controlled comparisons target scvi-tools 1.3.0")
    torch.set_num_threads(1)
    root.mkdir(exist_ok=False, parents=True)
    rng = np.random.default_rng(6203)
    genes = [f"gene_{i}" for i in range(9)]
    for name, cfg in NETWORKS.items():
        out = root / name
        out.mkdir()
        scvi.settings.seed = 6203

        def make_data(prefix, n):
            x = rng.normal(0, 1, size=(n,len(genes))).astype("f4")
            x[np.abs(x) < .6] = 0
            k = np.arange(n)
            obs = pd.DataFrame(dict(system=pd.Categorical(np.take(["s1","s2","s3"], k % 3)),
                                    chemistry=pd.Categorical(np.take(["A","B"], (k // 3) % 2)),
                                    platform=pd.Categorical(np.take(["p","q","r"], (k // 2) % 3)),
                                    age=rng.normal(size=n).astype("f4"), library=rng.normal(size=n).astype("f4")),
                               index=[f"{prefix}_{i}" for i in k])
            a = ad.AnnData(X=np.zeros_like(x), obs=obs, var=pd.DataFrame(index=genes))
            a.layers["residuals"] = x
            return a

        fit = make_data("fit",72)
        query = make_data("query",24)
        SysVI.setup_anndata(fit, layer="residuals", batch_key="system",
                            categorical_covariate_keys=["chemistry","platform"],
                            continuous_covariate_keys=["age","library"])
        model = SysVI(fit, prior="standard_normal", n_hidden=12, n_layers=3, n_latent=4,
                      embed_categorical_covariates=cfg["embedded"], dropout_rate=.15,
                      encoder_decoder_kwargs=dict(use_batch_norm=cfg["batch_norm"],
                                                  use_layer_norm=cfg["layer_norm"],
                                                  inject_covariates=cfg["inject"],
                                                  activation_fn=getattr(torch.nn,cfg["activation"])))
        model.train(max_epochs=3, train_size=.75, shuffle_set_split=True, batch_size=18,
                    devices=1, accelerator="cpu", enable_progress_bar=False, enable_model_summary=False,
                    enable_checkpointing=False, default_root_dir=str(out))
        export_encoder(model,out/"encoder.h5")
        means = model.get_latent_representation(adata=query, give_mean=True, batch_size=12)
        pd.DataFrame(means,index=query.obs_names,columns=[f"latent_{i+1}" for i in range(4)]).to_csv(
            out/"upstream.tsv", sep="\t", index_label="cell",float_format="%.9g")
        for category in ("system","chemistry","platform"):
            query.obs[category] = query.obs[category].cat.reorder_categories(
                query.obs[category].cat.categories[::-1])
        query = query[:, genes[::-1]].copy()
        for layout in ("dense","csr","csc"):
            data = query.copy()
            if layout != "dense":
                data.layers["residuals"] = getattr(sparse,layout+"_matrix")(data.layers["residuals"])
            data.write_h5ad(out/(layout+".h5ad"))


def check(root, jar, java, output):
    result = dict(scvi_tools="1.3.0", fit_cells_per_model=72, query_cells_per_model=24,
                  fit_epochs=3, heldout_cells_disjoint=True, jar_sha256=digest(jar), comparisons={})
    for name, cfg in NETWORKS.items():
        out = root / name
        cases = {}
        for layout in ("dense","csr","csc"):
            query = out/(layout+".h5ad")
            run = out/("java-"+layout)
            subprocess.run([java, "-jar", str(jar), "sysvi", "encode", "--input", str(query),
                            "--model", str(out/"encoder.h5"), "--out", str(run), "--no-config", "--no-log"], check=True)
            case = compare(out/"upstream.tsv", run/"latent.tsv")
            if case["coordinates_exceeding_tolerance"]:
                raise ValueError(f"Posterior means disagreed for {name} {layout}: {case}")
            cases[layout] = dict(case, query_sha256=digest(query))
        result["comparisons"][name] = dict(configuration=cfg, encoder_sha256=digest(out/"encoder.h5"), cases=cases)
    with output.open("x",encoding="utf-8",newline="\n") as handle:
        handle.write(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode",required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("root", type=Path)
    prep.add_argument("exporter", type=Path)
    chk = sub.add_parser("check")
    chk.add_argument("root", type=Path)
    chk.add_argument("jar", type=Path)
    chk.add_argument("output", type=Path)
    chk.add_argument("--java",default="java")
    a = p.parse_args()
    if a.mode == "prepare":
        prepare(a.root,a.exporter)
    else:
        check(a.root,a.jar,a.java,a.output)
