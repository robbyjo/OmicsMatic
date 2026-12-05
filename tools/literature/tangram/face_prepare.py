"""Prepare a stage-matched public reference for the P094 Visium comparisons."""
import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from typing import NamedTuple


class Section(NamedTuple):
    sample: str
    age: str
    cells: int
    categories: int
    spots: int
    spatial_genes: int
    published_genes: int
    author_reference: str


SECTIONS = {
    "A1": Section("half_9_5", "9.5", 15465, 52, 2162, 17083, 1539,
                  "P24123-1010_w9-5_annotation_transfered_face.h5ad"),
    "B1": Section("half_11_5", "11.5", 12588, 50, 3707, 18428, 1540,
                  "P24123-1009_w11-5_annotation_transfered_face.h5ad"),
}
LABEL = "general_annotation"


def categorical(obs, name):
    col = obs[name]
    codes = col["codes"][:]
    if (codes < 0).any():
        raise ValueError("Missing categories in public reference: " + name)
    return col["categories"].asstr()[:][codes]


def prepare(section, reference, spatial, output):
    spec = SECTIONS[section]
    output.mkdir(parents=False, exist_ok=False)
    with h5py.File(reference) as f, h5py.File(spatial) as st:
        obs = f["obs"]
        cells = np.flatnonzero(categorical(obs, "Sample") == spec.sample)
        if len(cells) != spec.cells or np.any(np.diff(cells) != 1):
            raise ValueError("Public stage-matched sample membership changed")
        start, stop = int(cells[0]), int(cells[-1]) + 1
        if set(categorical(obs, "Age")[start:stop]) != {spec.age} or "cell_types_cleaned" in obs:
            raise ValueError("Reference age or annotation schema changed")
        ids = obs[obs.attrs["_index"]].asstr()[start:stop]
        genes = f["var"][f["var"].attrs["_index"]].asstr()[:]
        labels = categorical(obs, LABEL)[start:stop]
        if len(set(labels)) != spec.categories or len(set(genes)) != len(genes) or len(set(ids)) != len(ids):
            raise ValueError("Public reference identifier or category population changed")
        block = f["X"]
        if tuple(block.attrs["shape"]) != (295141, 21237) or "log1p" not in f["uns"]:
            raise ValueError("Expected the published log-transformed expression atlas")
        ptr = block["indptr"][start:stop+1]
        lo, hi = int(ptr[0]), int(ptr[-1])
        vals = block["data"][lo:hi]
        idx = block["indices"][lo:hi]
        if not np.isfinite(vals).all() or np.any(vals < 0):
            raise ValueError("Missing, nonfinite or negative reference expression")
        matrix = csr_matrix((vals,idx,ptr-lo),shape=(len(ids),len(genes)))
        if tuple(st["X"].attrs["shape"]) != (spec.spots, spec.spatial_genes) or "tangram_ct_pred" in st["obsm"]:
            raise ValueError("Unexpected published section expression or score slots")
    # Each notebook explicitly calls log1p on the reference object before marker ranking.
    # The public X already has log1p metadata. Record the extra transform on this alternative.
    matrix.data = np.log1p(matrix.data)
    ref = ad.AnnData(X=matrix, obs=pd.DataFrame({LABEL:pd.Categorical(labels)}, index=ids),
                     var=pd.DataFrame(index=genes))
    ref.uns["log1p"] = {"base":None}
    file = output / "public-section-reference.h5ad"
    ref.write_h5ad(file)
    with file.open("rb") as stream:
        hasher = hashlib.sha256()
        for chunk in iter(lambda: stream.read(8 * 1024**2), b""):
            hasher.update(chunk)
        digest = hasher.hexdigest()
    record = dict(paper="P094", section=section, public_reference_sample=spec.sample, reference_age_weeks=float(spec.age),
                  reference_cells=len(ids), reference_genes=len(genes), reference_nonzero=int(matrix.nnz),
                  public_label=LABEL, public_categories=len(set(labels)), spatial_spots=spec.spots, spatial_genes=spec.spatial_genes,
                  author_reference=spec.author_reference,
                  author_label="cell_types_cleaned", original_label_available=False, original_reference_identity_verified=False,
                  preprocessing="Applied the notebook's explicit reference log1p step to the already log-transformed public X.",
                  reference_subset_sha256=digest)
    with (output/"preparation.json").open("x") as out:
        json.dump(record,out,indent=2); out.write("\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("section", choices=SECTIONS)
    for name in ("reference", "spatial", "output"):
        p.add_argument(name, type=Path)
    args=p.parse_args()
    prepare(args.section, args.reference, args.spatial, args.output)
