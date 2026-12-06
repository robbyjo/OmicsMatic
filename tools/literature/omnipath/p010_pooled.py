"""Prepare source-row-traced reference pairs from an entire expression assay using original Squidpy."""
import argparse
import hashlib
import json
from pathlib import Path
from unittest.mock import patch


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 << 20), b""):
            value.update(block)
    return value.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h5ad", required=True, type=Path)
    p.add_argument("--capture", nargs=2, action="append", required=True, metavar=("NAME", "CAPTURE_DIR"))
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    from importlib.metadata import version
    import anndata
    import h5py
    import hdf5plugin  # Registers the compression filters in the deposited matrix.
    import numpy as np
    import pandas as pd
    from scipy.sparse import csr_matrix
    from squidpy.gr._ligrec import PermutationTest
    if (version("squidpy"), version("pandas")) != ("1.6.1", "2.2.3"):
        raise ValueError("Install Squidpy 1.6.1 and pandas 2.2.3 for this comparison.")
    args.out.mkdir()
    with h5py.File(args.h5ad, "r") as file:
        array = file["X"]
        assert array.attrs["encoding-type"] == "csr_matrix"
        x = csr_matrix((array["data"][:], array["indices"][:], array["indptr"][:]), shape=tuple(array.attrs["shape"]))
        var = file["var"]
        genes = var[var.attrs["_index"]].asstr()[:]
        obs = file["obs"]
        ids = obs[obs.attrs["_index"]].asstr()[:]
    adata = anndata.AnnData(X=x, obs=pd.DataFrame(index=ids), var=pd.DataFrame(index=genes))
    assert adata.obs_names.is_unique and len(genes) == x.shape[1]
    pt = PermutationTest(adata, use_raw=False)
    # Use exactly the same float64 sparse pandas mean that Squidpy uses to resolve complexes.
    means = pt._data.mean(axis=0)
    assert list(means.index) == list(genes) and np.isfinite(means.to_numpy(dtype=float)).all()
    means_path = args.out/"gene-means.tsv"
    pd.DataFrame({"gene":genes, "mean_expression":means.to_numpy(dtype=float)}).to_csv(means_path, sep="\t", index=False)
    report = {"matrix":{"sha256":digest(args.h5ad), "cells":int(x.shape[0]), "features":int(x.shape[1]),
                         "stored_entries":int(x.nnz), "mean_expression_sha256":digest(means_path)}, "controls":[]}
    for name, raw_path in args.capture:
        group = args.out/name
        group.mkdir()
        source_path = Path(raw_path)/"live-original.tsv"
        data = pd.read_csv(source_path, sep="\t", dtype=str, keep_default_na=False)
        # A passive row marker tracks the upstream first-evidence row through complex expansion and deduplication.
        data["upstream_origin_row"] = np.arange(1, len(data)+1, dtype=int)
        for policy in ("min", "all"):
            with patch("omnipath.interactions.import_intercell_network", return_value=data.copy(deep=True)) as provider:
                result = pt.prepare(interactions=None, complex_policy=policy,
                                    transmitter_params={"categories":"ligand"}, receiver_params={"categories":"receptor"}).interactions
            assert provider.call_count == 1 and not result.empty
            pairs = result[["source","target","upstream_origin_row"]].reset_index(drop=True)
            assert pairs[["source","target"]].duplicated().sum() == 0
            target = group/(policy+".tsv")
            pairs.to_csv(target, sep="\t", index=False, lineterminator="\n")
            report["controls"].append({"resource":name, "complex_policy":policy, "reference_rows":len(data),
                                       "pairs":len(pairs), "pairs_with_origin_sha256":digest(target),
                                       "source_network_sha256":digest(source_path)})
        print("Prepared "+name, flush=True)
    (args.out/"ORIGINAL.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    main()
