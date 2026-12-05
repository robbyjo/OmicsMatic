# SPDX-License-Identifier: GPL-3.0-or-later
"""Run released Tangram 1.0.3 on supplied reference and spatial expression matrices."""
import argparse
import importlib.metadata as metadata
import json
import os
from pathlib import Path
import re
import sys


def run(args):
    try:
        import numpy as np
        import pandas as pd
        import scanpy as sc
        import scipy.sparse as sparse
        import tangram as tg
        import torch
        edition = metadata.version("tangram-sc")
    except (ImportError, OSError, metadata.PackageNotFoundError) as exc:
        print("Tangram dependencies are unavailable: " + str(exc), file=sys.stderr)
        return 3
    if edition != "1.0.3":
        print("Expected tangram-sc 1.0.3, found " + edition + ".", file=sys.stderr)
        return 3
    if args.device != "cpu":
        if not re.fullmatch(r"cuda(?::[0-9]+)?", args.device):
            raise ValueError("Select cpu, cuda or cuda:N for --device")
        device_index = int(args.device.split(":")[1]) if ":" in args.device else 0
        if not torch.cuda.is_available() or device_index >= torch.cuda.device_count():
            print("Requested CUDA device is unavailable. Select --device cpu or install the appropriate CUDA runtime.", file=sys.stderr)
            return 3
    torch.set_num_threads(args.threads)
    ref = sc.read_h5ad(args.reference)
    spatial = sc.read_h5ad(args.spatial)
    for desc, adata in (("reference", ref), ("spatial", spatial)):
        if adata.n_obs < 1 or adata.n_vars < 1 or not adata.obs_names.is_unique:
            raise ValueError(desc + " needs nonempty axes and uniquely named observations")
    if args.mode == "clusters" or args.rank_markers is not None:
        if args.annotation is None:
            raise ValueError("Provide --annotation for cluster mapping or marker ranking")
    if args.annotation and args.annotation not in ref.obs:
        raise ValueError("Reference obs does not contain the requested annotation")
    if args.prepared == "true":
        if args.markers or args.rank_markers:
            raise ValueError("--prepared true uses the training genes already stored in the H5ADs")
        for adata in (ref, spatial):
            if "training_genes" not in adata.uns or "overlap_genes" not in adata.uns:
                raise ValueError("Prepared data lack Tangram training_genes or overlap_genes. Run pp_adatas or omit --prepared.")
        if list(ref.uns["training_genes"]) != list(spatial.uns["training_genes"]):
            raise ValueError("Prepared training-gene axes disagree")
    else:
        markers = None
        if args.markers is not None:
            markers = Path(args.markers).read_text(encoding="utf-8").splitlines()
            if not markers or any(not x.strip() for x in markers):
                raise ValueError("Expected one nonempty gene identifier per marker-file line")
        elif args.rank_markers is not None:
            sc.tl.rank_genes_groups(ref, groupby=args.annotation, use_raw=False)
            ranked = pd.DataFrame(ref.uns["rank_genes_groups"]["names"]).iloc[:args.rank_markers]
            markers = list(np.unique(ranked.melt().value.values))
        tg.pp_adatas(ref, spatial, genes=markers)
    training = list(ref.uns["training_genes"])
    if not training:
        raise ValueError("No shared training genes remain after preprocessing")
    prior = None if args.density_prior == "none" else args.density_prior
    mapping = tg.map_cells_to_space(ref, spatial, mode=args.mode,
                                    cluster_label=args.annotation if args.mode == "clusters" else None,
                                    device=args.device, learning_rate=args.learning_rate, num_epochs=args.epochs,
                                    density_prior=prior, lambda_d=args.lambda_d, scale=args.scale == "true",
                                    random_state=args.seed, verbose=False)
    if not mapping.var_names.equals(spatial.obs_names) or not np.isfinite(mapping.X).all():
        raise ValueError("Mapping has inconsistent spatial identities or nonfinite values")
    if np.any(mapping.X < 0) or not np.allclose(mapping.X.sum(axis=1), 1, atol=1e-5):
        raise ValueError("Invalid mapping probabilities")
    result = Path(args.out)
    mapping.write_h5ad(result / "mapping.h5ad")
    if args.annotation:
        tg.project_cell_annotations(mapping, spatial, annotation=args.annotation)
        scores = spatial.obsm["tangram_ct_pred"]
        if not scores.index.equals(spatial.obs_names) or not np.isfinite(scores.to_numpy()).all():
            raise ValueError("Invalid spatial annotation scores")
        scores.to_csv(result / "cell-type-scores.tsv", sep="\t", index_label="spot_id")
    if args.project_genes == "true":
        genes = tg.project_genes(mapping, ref, cluster_label=args.annotation if args.mode == "clusters" else None,
                                 scale=args.scale == "true")
        values = genes.X.data if sparse.issparse(genes.X) else genes.X
        if not genes.obs_names.equals(spatial.obs_names) or not np.isfinite(values).all():
            raise ValueError("Invalid spatial gene projection")
        genes.write_h5ad(result / "gene-expression.h5ad")
    runtime = dict(tangram=edition, torch=torch.__version__, numpy=np.__version__, scanpy=sc.__version__,
                   anndata=metadata.version("anndata"), pandas=pd.__version__, device=args.device,
                   mode=args.mode, epochs=args.epochs, seed=args.seed, python_hash_seed=os.environ.get("PYTHONHASHSEED"),
                   density_prior=args.density_prior, lambda_d_effective=(1 if prior is not None and args.lambda_d == 0 else args.lambda_d),
                   scale=args.scale == "true", annotation=args.annotation,
                   reference_cells=ref.n_obs, spatial_locations=spatial.n_obs, mapping_rows=mapping.n_obs,
                   training_genes=len(training), overlap_genes=len(ref.uns["overlap_genes"]))
    (result / "runtime.json").write_text(json.dumps(runtime, indent=2) + "\n", encoding="utf-8")
    if args.seed == 0:
        (result / "WARNINGS.md").write_text("# Tangram warnings and required actions\n\nTangram 1.0.3 ignores optimizer seed zero. Supply a positive --seed to repeat the random initialization.\n")
    return 0


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "spatial", "out"):
        cli.add_argument("--" + name, required=True)
    cli.add_argument("--mode", choices=["cells", "clusters"], default="cells")
    cli.add_argument("--annotation")
    panel = cli.add_mutually_exclusive_group()
    panel.add_argument("--markers")
    panel.add_argument("--rank-markers", type=int)
    cli.add_argument("--density-prior", choices=["rna_count_based", "uniform", "none"], default="rna_count_based")
    cli.add_argument("--device", default="cpu")
    cli.add_argument("--epochs", type=int, default=1000)
    cli.add_argument("--seed", type=int)
    cli.add_argument("--threads", type=int, default=1)
    cli.add_argument("--learning-rate", type=float, default=0.1)
    cli.add_argument("--lambda-d", type=float, default=0)
    cli.add_argument("--prepared", choices=["true", "false"], default="false")
    cli.add_argument("--scale", choices=["true", "false"], default="true")
    cli.add_argument("--project-genes", choices=["true", "false"], default="false")
    try:
        sys.exit(run(cli.parse_args()))
    except Exception as failure:
        print("Tangram analysis failed: " + str(failure), file=sys.stderr)
        sys.exit(2)
