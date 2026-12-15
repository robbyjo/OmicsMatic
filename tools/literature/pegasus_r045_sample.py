"""Extract the first complete R045 snRNA sample from the published sparse matrix."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import shutil
import tempfile
import zipfile
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


SOURCE_SHA256 = "d1f4ee7a8a073fd2df591b8a53c030af1da6f954087c4ab852f381276bb9aa47"
MATRIX_SHA256 = "6e87d01f97f30f65c6c50fb643004fd0903b3da9a8011334e3c053c8598c2eaa"
BLOCK = 1024 * 1024


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * BLOCK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_vector_header(stream):
    version = np.lib.format.read_magic(stream)
    reader = {(1, 0): np.lib.format.read_array_header_1_0,
              (2, 0): np.lib.format.read_array_header_2_0}[version]
    shape, fortran, dtype = reader(stream)
    if len(shape) != 1 or dtype.hasobject or fortran:
        raise ValueError("Expected a one-dimensional numeric vector in the published NPZ")
    return shape[0], dtype


def read_block(stream, length, dtype):
    data = stream.read(length * dtype.itemsize)
    if len(data) != length * dtype.itemsize:
        raise EOFError("Incomplete count-matrix array")
    return np.frombuffer(data, dtype=dtype)


def selected_entries(archive, sample_rows, n_cells):
    lookup = np.full(n_cells, -1, dtype=np.int32)
    lookup[sample_rows] = np.arange(len(sample_rows), dtype=np.int32)
    coordinates = []
    positions = []
    with archive.open("row.npy") as source:
        count, dtype = read_vector_header(source)
        for start in range(0, count, BLOCK):
            rows = read_block(source, min(BLOCK, count - start), dtype)
            if rows.min() < 0 or rows.max() >= n_cells:
                raise ValueError("Row outside the source cell axis")
            local_rows = lookup[rows]
            indices = np.flatnonzero(local_rows >= 0)
            if indices.size:
                coordinates.append(local_rows[indices])
                positions.append(indices.astype(np.int64) + start)
    return count, np.concatenate(coordinates), np.concatenate(positions)


def values_at(archive, member, positions, expected_count):
    with archive.open(member) as source:
        count, dtype = read_vector_header(source)
        if count != expected_count:
            raise ValueError(f"Coordinate count differs in {member}")
        output = np.empty(positions.size, dtype=dtype)
        previous = 0
        for start in range(0, int(positions[-1]) + 1, BLOCK):
            length = min(BLOCK, count - start)
            block = read_block(source, length, dtype)
            stop = int(np.searchsorted(positions, start + length))
            if stop > previous:
                output[previous:stop] = block[positions[previous:stop] - start]
            previous = stop
        if previous != output.size:
            raise EOFError(f"Missing selected coordinates in {member}")
    return output


def extract(archive_path, output):
    if output.exists():
        raise FileExistsError(f"Use a new output directory: {output}")
    if file_sha256(archive_path) != SOURCE_SHA256:
        raise ValueError("Published snRNA-seq.zip SHA-256 differs")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="pegasus-r045-", dir=output.parent) as scratch:
        work = Path(scratch)
        with zipfile.ZipFile(archive_path) as outer:
            cells = outer.read("RNA_cellnames.txt").decode("utf-8").splitlines()
            features = [r[0] for r in csv.reader(io.StringIO(
                outer.read("RNA_genenames.txt").decode("utf-8")))]
            matrix_path = work / "matrix.npz"
            with outer.open("RNA_count_mat.npz") as src, matrix_path.open("wb") as dest:
                shutil.copyfileobj(src, dest, 8 * BLOCK)
        if file_sha256(matrix_path) != MATRIX_SHA256:
            raise ValueError("Published sparse count member SHA-256 differs")
        if len(set(cells)) != len(cells) or len(set(features)) != len(features):
            raise ValueError("Duplicate deposited cell or feature identifiers")
        sample = cells[0].rsplit("-", 1)[0]
        chosen = [i for i, name in enumerate(cells) if name.rsplit("-", 1)[0] == sample]
        with zipfile.ZipFile(matrix_path) as archive:
            shape = tuple(np.load(archive.open("shape.npy"), allow_pickle=False))
            matrix_format = np.load(archive.open("format.npy"), allow_pickle=False).item()
            if shape != (len(cells), len(features)) or matrix_format != b"coo":
                raise ValueError("Expected the deposited cells-by-genes COO matrix")
            count, rows, positions = selected_entries(archive, chosen, len(cells))
            columns = values_at(archive, "col.npy", positions, count)
            values = values_at(archive, "data.npy", positions, count)
        if (columns.min() < 0 or columns.max() >= len(features) or
                not np.isfinite(values).all() or (values < 0).any() or
                not np.equal(values, np.floor(values)).all()):
            raise ValueError("Invalid source feature coordinate or RNA count")
        matrix = sparse.coo_matrix((values, (rows, columns)),
                                   shape=(len(chosen), len(features))).tocsr()
        matrix.sort_indices()
        selected_names = [cells[i] for i in chosen]
        obs = pd.DataFrame({"Channel": pd.Categorical([sample] * len(chosen))},
                           index=pd.Index(selected_names, name="barcode"))
        var = pd.DataFrame(index=pd.Index(features, name="feature"))
        panel = anndata.AnnData(X=matrix, obs=obs, var=var)
        result = work / "result"
        result.mkdir()
        h5ad = result / "counts.h5ad"
        panel.write_h5ad(h5ad, compression="gzip")
        reopened = anndata.read_h5ad(h5ad)
        if ((reopened.X != matrix).nnz or list(reopened.obs_names) != selected_names or
                list(reopened.var_names) != features or
                list(reopened.obs["Channel"]) != [sample] * len(chosen)):
            raise ValueError("H5AD matrix, metadata or axes changed on readback")
        with gzip.open(result / "matrix.mtx.gz", "wb", compresslevel=1) as stream:
            mmwrite(stream, matrix.T, field="integer", symmetry="general")
        for file, labels in (("features.tsv.gz", features), ("barcodes.tsv.gz", selected_names)):
            with gzip.open(result / file, "wt", encoding="utf-8", newline="") as stream:
                stream.writelines(name + "\n" for name in labels)
        summary = {"source_sha256": SOURCE_SHA256, "matrix_member_sha256": MATRIX_SHA256,
                   "sample": sample, "source_shape": [len(cells), len(features)],
                   "source_coordinate_entries": count, "selected_shape": list(matrix.shape),
                   "selected_nonzeros": int(matrix.count_nonzero()),
                   "count_sum": int(matrix.sum(dtype=np.float64)),
                   "source_dtype": str(matrix.dtype), "h5ad_sha256": file_sha256(h5ad)}
        (result / "selection.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        result.rename(output)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(extract(args.archive, args.out)))
