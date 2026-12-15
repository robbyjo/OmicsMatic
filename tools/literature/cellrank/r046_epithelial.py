"""Prepare the public duodenum/ileum comparison from the Pan-GI epithelial atlas."""
import argparse
import hashlib
import json
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np

SOURCE_SHA256 = "5378529402012147904f0d18860ac18b93761bd412103eee7b1421fa160aa34b"


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def write_checked(panel, path):
    panel.write_h5ad(path, compression="gzip")
    restored = ad.read_h5ad(path)
    if not restored.obs_names.equals(panel.obs_names) or not restored.var_names.equals(panel.var_names):
        raise ValueError("Cell or gene identifiers changed during H5AD readback")
    if (restored.X != panel.X).nnz or (restored.obsp["connectivities"] != panel.obsp["connectivities"]).nnz:
        raise ValueError("Expression or connectivity values changed during H5AD readback")
    return dict(bytes=path.stat().st_size, sha256=digest(path))


def prepare(source, destination):
    if destination.exists():
        raise FileExistsError(f"Use a new output directory: {destination}")
    if digest(source) != SOURCE_SHA256:
        raise ValueError("Input differs from the verified 24_Extended_Pan-GI_atlas_Epi_SI_AP_20241119.h5ad")
    atlas = ad.read_h5ad(source)
    obs = atlas.obs
    duo = (obs["organ_unified"] == "duodenum") & (obs["disease"] == "normal")
    ileum = (obs["organ_unified"] == "ileum") & (obs["disease"] == "Crohn disease")
    selected = (duo | ileum).to_numpy()
    if tuple(atlas.shape) != (72356, 35461) or (int(duo.sum()), int(ileum.sum())) != (12001, 8789):
        raise ValueError("The deposited feature, tissue or disease counts differ")
    if not atlas.obs_names.is_unique or not atlas.var_names.is_unique:
        raise ValueError("Expected unique deposited identifiers")
    columns = ["organ_unified", "disease", "sampleID", "level_3_annot"]
    panel = ad.AnnData(X=atlas.X[selected].tocsr(), obs=obs.loc[selected, columns].copy(),
                       var=atlas.var.loc[:, ["feature_name", "feature_is_filtered"]].copy())
    for key in ["connectivities", "distances"]:
        panel.obsp[key] = atlas.obsp[key].tocsr()[selected][:, selected].tocsr()
    panel.obsm["X_scANVI"] = atlas.obsm["X_scANVI"][selected].copy()
    panel.uns["neighbors"] = atlas.uns["neighbors"].copy()
    graph = panel.obsp["connectivities"].copy()
    graph.eliminate_zeros()
    isolated = int(np.count_nonzero(np.diff(graph.indptr) == 0))
    summary = dict(source_sha256=SOURCE_SHA256, source_shape=list(atlas.shape),
                   selected_shape=list(panel.shape), healthy_duodenum=int(duo.sum()),
                   crohn_ileum=int(ileum.sum()), selected_expression_entries=int(panel.X.nnz),
                   source_layers=list(atlas.layers), source_embeddings=list(atlas.obsm),
                   source_has_ct_score="ct_score" in obs, source_has_Ms="Ms" in atlas.layers,
                   expressed_features=int(np.count_nonzero(panel.X.getnnz(axis=0))),
                   induced_graph_nonzero=int(graph.nnz), isolated_induced_graph_rows=isolated)
    destination.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as temporary:
        work = Path(temporary) / "result"
        work.mkdir()
        summary["induced"] = write_checked(panel, work / "induced.h5ad")
        if isolated:
            import scanpy as sc
            # Only scANVI coordinates are deposited. The notebook names scVI.
            sc.pp.neighbors(panel, n_pcs=10, n_neighbors=30, random_state=0, use_rep="X_scANVI")
            graph = panel.obsp["connectivities"].tocsr()
            graph.eliminate_zeros()
            if np.any(np.diff(graph.indptr) == 0):
                raise ValueError("The reconstructed graph still has isolated cells")
            summary["reconstructed_graph_entries"] = int(graph.nnz)
            summary["reconstructed"] = write_checked(panel, work / "reconstructed.h5ad")
        (work / "selection.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")
        work.rename(destination)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.source, args.out), indent=2))
