# SPDX-License-Identifier: GPL-3.0-or-later
"""Run both scib-metrics benchmark profiles directly on the synthetic inputs."""
import argparse
from pathlib import Path
from importlib.metadata import version
import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmwrite
from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation


def run(data_dir, output, profile):
    output.mkdir(parents=True, exist_ok=False)
    r020 = profile == "r020"
    if r020 and version("scib-metrics") != "0.3.3":
        raise ValueError("The R020 profile requires scib-metrics 0.3.3")
    data = ad.read_h5ad(data_dir / ("duplicates.h5ad" if r020 else "control.h5ad"))
    names = ["baseline", "integrated"]
    if r020:
        while True:
            retained = [set(pd.DataFrame(data.obsm[key], index=data.obs_names).drop_duplicates().index) for key in names]
            selected = list(retained[0].intersection(*retained[1:]))
            if len(selected) == data.n_obs:
                break
            data = data[selected].copy()
    bio = BioConservation(nmi_ari_cluster_labels_leiden=True, nmi_ari_cluster_labels_kmeans=False) if r020 else BioConservation()
    batch = BatchCorrection(pcr_comparison=False) if r020 else BatchCorrection()
    benchmark = Benchmarker(data, batch_key="batch", label_key="label", embedding_obsm_keys=names,
                            pre_integrated_embedding_obsm_key="baseline", bio_conservation_metrics=bio,
                            batch_correction_metrics=batch, n_jobs=1)
    benchmark.prepare()
    for key in names:
        obj = benchmark._emb_adatas[key]
        if r020:
            dist = obj.obsp["90_distances"]
            counts = np.unique(dist.nonzero()[0], return_counts=True)[1]
            if np.unique(counts).size > 1:
                obj = obj[np.diff(dist.indptr) == 89].copy()
                benchmark._emb_adatas[key] = obj
        if key == "integrated":
            for k in (15, 50, 90):
                for kind in ("distances","connectivities"):
                    if version("scib-metrics") == "0.3.3":
                        graph = obj.obsp["%d_%s" % (k,kind)]
                    else:
                        graph = getattr(obj.uns["%d_neighbor_res" % k], "knn_graph_" + kind)
                    mmwrite(str(output / ("%d-%s.mtx" % (k,kind))), graph, symmetry="general")
            obj.obs[["batch","label"]].rename_axis("cell").to_csv(output / "cells.tsv",sep="\t")
    if r020:
        import igraph
        import random
        igraph.set_random_number_generator(random.Random(27))
    benchmark.benchmark()
    for scale, kind in ((False,"raw"),(True,"scaled")):
        scores = benchmark.get_results(min_max_scale=scale)
        scores.to_csv(output / ("scores-"+kind+".tsv"),sep="\t",index_label="Embedding",na_rep="NA")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--profile", choices=["standard","r020"], default="standard")
    arguments = parser.parse_args()
    run(arguments.data, arguments.out, arguments.profile)
