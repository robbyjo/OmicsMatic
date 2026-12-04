"""Compare facial excerpt conversions to an independently recovered sparse slice of the published bin-50 atlas."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import io, sparse


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(2**20), b""):
            h.update(part)
    return h.hexdigest()


def load_csr(group):
    dims = group.attrs.get("shape", group.attrs.get("h5sparse_shape"))
    return sparse.csr_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=tuple(dims))


def labels(group):
    return group["_index"].asstr()[:].tolist()


def reference(path):
    require(digest(path) == "021c2497955e7ce706e90f4c5c5e04f351c1a7ba987b528160a48b9ea768328f",
            "The input differs from the published facial deposit")
    with h5py.File(path) as f:
        rows = np.linspace(0, 41441, 512, dtype=int)
        names = labels(f["var"])
        spots = [s.decode() for s in f["obs/_index"][rows]]
        x = f["X"]
        ptr = x["indptr"][:]
        blocks = []
        for i in rows:
            a, b = ptr[i:i+2]
            v = np.expm1(x["data"][a:b])
            # Infer the retained library size independently from the scaling of a singleton.
            library = round(10000 / np.min(v))
            counts = np.rint(v*library/10000).astype(np.int64)
            total = f["obs/total_counts"][i]
            require(sum(counts) == library and library <= total < 2*library and min(counts) == 1
                    and np.allclose(np.log1p(counts*10000/library), x["data"][a:b], rtol=0, atol=1e-11),
                    "Inconsistent normalization or library size")
            blocks.append(sparse.csr_matrix((counts, x["indices"][a:b], [0, len(counts)]), shape=(1, len(names))))
        matrix = sparse.vstack(blocks, format="csr")
        active = np.asarray(matrix.getnnz(axis=0) > 0).ravel()
        return spots, np.array(names)[active].tolist(), matrix[:,active]


def compare_matrix(spots, genes, matrix, xy, source):
    expected_spots, expected_genes, expected_matrix = source
    require(len(set(spots)) == len(spots) and set(spots) == set(expected_spots), "Spot identifiers differ")
    require(len(set(genes)) == len(genes) and set(genes) == set(expected_genes), "Gene identifiers differ")
    spot_index = {key: pos for pos, key in enumerate(spots)}
    gene_index = {key: pos for pos, key in enumerate(genes)}
    positions = [spot_index[k] for k in expected_spots]
    aligned = matrix.tocsr()[positions][:,[gene_index[k] for k in expected_genes]]
    require(aligned.shape == expected_matrix.shape and aligned.nnz == expected_matrix.nnz and
            (aligned != expected_matrix).nnz == 0, "A retained count or its sparse support differs")
    coordinates = np.array([[int(k)>>32, int(k)&0xffffffff] for k in spots])
    require(np.array_equal(coordinates, xy), "Physical bin anchors differ")
    return {"spots": len(spots), "genes": len(genes), "nonzero_pairs": int(aligned.nnz),
            "molecules": int(aligned.sum()), "unequal_counts": 0, "all_coordinates_equal": True,
            "spot_order_sha256": hashlib.sha256("\n".join(spots).encode()).hexdigest(),
            "gene_order_sha256": hashlib.sha256("\n".join(genes).encode()).hexdigest()}


def anndata(path, source):
    with h5py.File(path) as f:
        spots, genes = labels(f["obs"]), labels(f["var"])
        xy = f["obsm/spatial"][:]
        actual = compare_matrix(spots, genes, load_csr(f["X"]), xy, source)
        require("raw" in f, "The requested raw checkpoint is absent")
        raw = compare_matrix(spots, labels(f["raw/var"]), load_csr(f["raw/X"]), xy, source)
        require(raw == actual, "The raw checkpoint differs")
        return dict(actual, raw_checkpoint_exact=True, file_sha256=digest(path))


def native(path, source):
    with (path/"spots.tsv").open(encoding="utf-8") as obs, (path/"genes.tsv").open(encoding="utf-8") as var:
        spot_rows = list(csv.DictReader(obs, delimiter="\t"))
        genes = [r["gene_id"] for r in csv.DictReader(var, delimiter="\t")]
    with gzip.open(path/"matrix.mtx.gz","rb") as stream:
        matrix = io.mmread(stream)
    return compare_matrix([r["spot"] for r in spot_rows], genes, matrix,
                          [[int(r["x"]),int(r["y"])] for r in spot_rows], source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--h5ad", action="append", nargs=2, metavar=("PROFILE","PATH"), required=True)
    parser.add_argument("--native", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    source = reference(args.source)
    outputs = {name: anndata(Path(path), source) for name, path in args.h5ad}
    require(len(outputs) == len(args.h5ad), "Repeated profile")
    if args.native is not None:
        outputs["native_bin50"] = native(args.native, source)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(dict(source_sha256=digest(args.source), comparisons=outputs,
                       source_resolution=50, original_gef_available=False), stream, indent=2)
        stream.write("\n")
