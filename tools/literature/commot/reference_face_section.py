"""Run the craniofacial study's COMMOT call directly on the complete public tissue section."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import time

import anndata
import commot
from pkg_resources import get_distribution
from scipy import sparse


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            result.update(block)
    return result.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if get_distribution("commot").version != "0.0.3" or os.environ.get("PYTHONHASHSEED") != "0":
        raise ValueError("Use COMMOT 0.0.3 and PYTHONHASHSEED=0")
    args.out.mkdir(exist_ok=False)
    start = time.monotonic()
    adata = anndata.read_h5ad(args.input)
    if adata.shape != (41442, 25417) or "spatial" not in adata.obsm or not sparse.issparse(adata.X):
        raise ValueError("Expected the full prepared public section")
    all_pairs = commot.pp.ligand_receptor_database(signaling_type="Secreted Signaling", database="CellChat", species="human")
    pairs = commot.pp.filter_lr_database(all_pairs, adata, min_cell_pct=0.05)
    pairs.to_csv(args.out / "filtered-pairs.tsv", sep="\t", index=False)
    fields = dict(doi="10.1038/s41588-026-02748-y", study_code_commit="ea1a5fcc81495d889c3d4252f62d658ce53df0b2",
                  input_sha256=sha256(args.input), spots=int(adata.n_obs), genes=int(adata.n_vars),
                  original_database_rows=int(len(all_pairs)), filtered_database_rows=int(len(pairs)),
                  filtered_pairs_sha256=sha256(args.out / "filtered-pairs.tsv"), distance=500,
                  minimum_expression_fraction=0.05, coordinate_key="spatial", database_name="cellchat",
                  heteromeric=True, pathway_sum=True, python_hash_seed=0)
    print(json.dumps(fields), flush=True)
    commot.tl.spatial_communication(adata, database_name="cellchat", df_ligrec=pairs, dis_thr=500,
                                    heteromeric=True, pathway_sum=True)
    output = args.out / "augmented.h5ad"
    adata.write_h5ad(output)
    fields.update(augmented_sha256=sha256(output), solver_matrix_count=sum(k.startswith("commot-cellchat-") for k in adata.obsp),
                  wall_seconds=time.monotonic()-start)
    (args.out / "reference.json").write_text(json.dumps(fields, indent=2)+"\n")
    print(json.dumps(fields), flush=True)


if __name__ == "__main__":
    main()
