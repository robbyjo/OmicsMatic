"""Run both DeepRVAT 1.0.0 scoring interpretations through the unmodified upstream workflow APIs.

Uses the original example phenotype file and released association configuration, whose sample order is
checked against the supplied HDF5. Write scientific arrays only to a private output directory.
"""
import argparse
from pathlib import Path
import tempfile
import yaml
import numpy as np
import pandas as pd
import h5py
import torch
import zarr
from omicsmatic_deeprvat_assets import verified_assets
from deeprvat.deeprvat.associate import make_dataset_, load_models, compute_burdens_, average_burdens


def run(args):
    torch.set_num_threads(1)
    import sys
    config, cks = verified_assets(Path(sys.prefix).parent / "assets")
    # Reconstruct the association dataset options from the publication's example.
    artifact = args.example
    template = yaml.safe_load((artifact / "config/deeprvat_input_pretrained_models_config.yaml").read_text())
    names = config["rare_variant_annotations"]
    pfile = args.out / "paired-phenotypes.parquet"
    with h5py.File(args.h5, "r") as h:
        samples = list(h["samples"].asstr()[:])
    cov = pd.read_parquet(artifact / "phenotypes.parquet")
    cov.index = cov.index.astype(str)
    cov.loc[samples].to_parquet(pfile)
    thresholds = {k: k + " " + s for k, s in template["association_testing_data_thresholds"].items()}
    cols = list(names)
    for i, k in enumerate(thresholds):
        cols.insert(i + 1, k)
    ds_config = {
        "phenotype_file": str(pfile), "x_phenotypes": template["covariates"],
        "y_phenotypes": [template["phenotypes_for_association_testing"][0]],
        "standardize_xpheno": False, "annotations": cols,
        "annotation_file": str(artifact / "annotations.parquet"),
        "use_rare_variants": True, "use_common_variants": False, "min_common_af": {"MAF": 0.01},
        "gene_file": str(artifact / "protein_coding_genes.parquet"),
        "rare_embedding": {"type": "PaddedAnnotations", "config": {"annotations": names,
            "gene_file": str(artifact / "protein_coding_genes.parquet"), "thresholds": thresholds,
            "low_memory": True, "verbose": False}},
    }
    full = {"association_testing_data": {"gt_file": str(args.h5), "variant_file": str(artifact / "variants.parquet"),
            "dataset_config": ds_config, "dataloader_config": {"batch_size": 16, "num_workers": 0}}}
    ds = make_dataset_(full)
    cpu = torch.device("cpu")
    if args.grouping == "source":
        models = load_models(config, tuple(cks), device=cpu)
    else:
        models = {}
        for f in cks:
            models.update(load_models(config, (f,), device=cpu))
    all_ids = []
    start = 0
    chunk_size = (len(samples) + 4) // 5
    with tempfile.TemporaryDirectory(dir=args.out) as scratch:
        for chunk in range((len(samples) + chunk_size - 1) // chunk_size):
            genes, burden, ids = compute_burdens_(False, full, ds, scratch, models, n_chunks=5, chunk=chunk, device=cpu)
            if chunk == 0:
                all_scores = zarr.open(str(Path(scratch) / "all.zarr"), mode="w", shape=(len(samples), len(genes), 30),
                                       dtype="float32", chunks=(16, min(len(genes), 512), 30))
            all_scores[start:start+len(ids)] = burden[:]
            all_ids.extend(str(s) for s in ids[:])
            start += len(ids)
        if all_ids != samples:
            raise ValueError("Direct original changed the sample axis.")
        np.save(args.out / "burdens.npy", all_scores[:], allow_pickle=False)
        # Invoke the independent published Click callback to aggregate the original Zarr outputs.
        meanpath = str(Path(scratch) / "mean.zarr")
        average_burdens.callback(chunk=0, n_chunks=1,
                                 agg_fct="mean", repeats=tuple(range(30)), burden_file=str(Path(scratch) / "all.zarr"),
                                 burden_out_file=meanpath)
        np.save(args.out / "mean-burden.npy", zarr.open(meanpath, mode="r")[:, :, 0], allow_pickle=False)
    (args.out / "samples.tsv").write_text("sample_id\n" + "\n".join(all_ids) + "\n")
    (args.out / "genes.tsv").write_text("gene_id\n" + "\n".join(map(str, genes)) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5", type=Path, required=True)
    parser.add_argument("--example", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--grouping", choices=("source", "individual"), required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    run(args)
