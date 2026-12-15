"""Extract the original counts for the first donor in the published P024 RADC atlas."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import fsspec
import h5py
import numpy as np
from scipy import io, sparse
from threadpoolctl import threadpool_limits


DATASET = "ece85f2f-a73a-439a-8d83-f07cb763ea54"
URL = f"https://datasets.cellxgene.cziscience.com/{DATASET}.h5ad"
SOURCE_SIZE = 6282594824
SOURCE_SHAPE = (693682, 34176)


def feature_names(column):
    if isinstance(column, h5py.Dataset):
        return column.asstr()[:]
    return column["categories"].asstr()[:][column["codes"][:]]


def read_panel(h5):
    matrix = h5["X"]
    if tuple(matrix.attrs["shape"]) != SOURCE_SHAPE or matrix.attrs["encoding-type"] != "csr_matrix":
        raise ValueError("Unexpected published dimensions or count representation")
    codes = h5["obs/donor_id/codes"][:]
    if codes[0] < 0:
        raise ValueError("First cell has no donor identifier")
    positions = np.flatnonzero(codes == codes[0])
    groups = np.split(positions, np.flatnonzero(np.diff(positions) != 1) + 1)
    pointers = matrix["indptr"][:]
    widths = pointers[positions + 1] - pointers[positions]
    data = np.empty(int(widths.sum()), dtype=matrix["data"].dtype)
    indices = np.empty(data.size, dtype=matrix["indices"].dtype)
    barcodes = []
    obs_index = h5["obs"][h5["obs"].attrs["_index"]].asstr()
    offset = 0
    for group in groups:
        start, stop = int(group[0]), int(group[-1]) + 1
        lo, hi = int(pointers[start]), int(pointers[stop])
        size = hi - lo
        data[offset:offset + size] = matrix["data"][lo:hi]
        indices[offset:offset + size] = matrix["indices"][lo:hi]
        barcodes.extend(obs_index[start:stop])
        offset += size
    if len(set(barcodes)) != len(positions) or offset != data.size:
        raise ValueError("Incomplete count or identifier extraction")
    counts = data.astype(np.int64)
    if not np.array_equal(data, counts) or (counts < 0).any():
        raise ValueError("Published X contains values other than nonnegative integral counts")
    gene_ids = h5["var"][h5["var"].attrs["_index"]].asstr()[:]
    symbols = feature_names(h5["var/feature_name"])
    panel = sparse.csr_matrix((counts, indices, np.r_[0, np.cumsum(widths, dtype=np.int64)]),
                              shape=(len(positions), len(gene_ids)))
    if not panel.has_canonical_format:
        raise ValueError("Unexpected noncanonical sparse input")
    return panel, barcodes, gene_ids, symbols, positions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new directory for the gene-by-cell matrix and axis files")
    args = parser.parse_args()
    with fsspec.open(URL, mode="rb", block_size=2**20, cache_type="blockcache", cache_options={"maxblocks":80}) as stream:
        if stream.size != SOURCE_SIZE:
            raise ValueError("The versioned H5AD has an unexpected byte length")
        with h5py.File(stream) as h5:
            panel, barcodes, genes, symbols, positions = read_panel(h5)
    args.out.mkdir(parents=True, exist_ok=False)
    with gzip.open(args.out / "matrix.mtx.gz", "wb", compresslevel=1) as handle, threadpool_limits(limits=2):
        io.mmwrite(handle, panel.T.tocoo(), field="integer", symmetry="general")
    with gzip.open(args.out / "barcodes.tsv.gz", "wt", encoding="utf-8") as handle:
        handle.writelines(barcode + "\n" for barcode in barcodes)
    with gzip.open(args.out / "features.tsv.gz", "wt", encoding="utf-8") as handle:
        for identifier, symbol in zip(genes, symbols):
            handle.write(f"{identifier}\t{symbol}\tGene Expression\n")
    with gzip.open(args.out / "row-index.tsv.gz", "wt", encoding="utf-8") as handle:
        handle.writelines(f"{position}\n" for position in positions)
    digests = {}
    for path in sorted(args.out.glob("*.gz")):
        digest = hashlib.sha256()
        with gzip.open(path, "rb") as handle:
            for block in iter(lambda:handle.read(1024 * 1024), b""):
                digest.update(block)
        digests[path.name] = digest.hexdigest()
    print(json.dumps({"source":URL, "shape":panel.shape, "stored_entries":panel.nnz, "uncompressed_sha256":digests}))


if __name__ == "__main__":
    main()
