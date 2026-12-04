"""Compare a serialized cell-bin H5AD with the counts encoded in its source GEF."""
import numpy as np
from scipy import sparse


def strings(values):
    return [v.decode("utf-8").rstrip("\0") if isinstance(v, (bytes, np.bytes_)) else str(v)
            for v in values]


def require(condition, detail):
    if not condition:
        raise ValueError("Cell-bin GEF count integrity check failed: " + detail)


def field_names(dataset, required):
    fields = set(dataset.dtype.names or ())
    require(set(required) <= fields, "%s lacks fields %s" % (dataset.name, sorted(set(required) - fields)))


def names_to_columns(source_genes, adata):
    target = list(map(str, adata.var_names))
    require(len(set(target)) == len(target), "output feature identifiers are ambiguous")
    indexes = {name: i for i, name in enumerate(target)}
    for field in ("geneID", "geneName"):
        if field not in source_genes.dtype.names:
            continue
        raw = strings(source_genes[field])
        candidates = [(field, raw)]
        if field == "geneName":
            # Historical Stereopy can integrate numbered copies of a gene symbol.
            symbols = []
            for name in raw:
                prefix, sep, suffix = name.rpartition("_")
                symbols.append(prefix if sep and prefix and suffix.isnumeric() else name)
            candidates.append(("geneName with Stereopy numeric suffix removal", symbols))
        for method, names in candidates:
            if set(names) == set(target):
                return np.asarray([indexes[n] for n in names], dtype=np.int64), method
    raise ValueError("Cell-bin GEF count integrity check failed: source gene identifiers do not account for every H5AD feature.")


def rows_for_cells(cells, adata):
    names = list(map(str, adata.obs_names))
    require(len(cells) == len(names), "input cell count differs from H5AD")
    xy = np.column_stack((cells["x"], cells["y"])).astype(np.int64)
    if "spatial" in adata.obsm:
        observed = np.asarray(adata.obsm["spatial"])[:, :2]
    else:
        require("x" in adata.obs and "y" in adata.obs, "H5AD has no spatial coordinates")
        observed = np.asarray(adata.obs[["x", "y"]])
    require(observed.shape == xy.shape, "spatial coordinate shape differs")
    packed = ((xy[:, 0].astype(np.uint64) << np.uint64(32)) |
              (xy[:, 1].astype(np.uint64) & np.uint64(0xffffffff)))
    candidates = [("packed centroid", strings(packed))]
    if "id" in cells.dtype.names:
        candidates.append(("source cell id", strings(cells["id"])))
    by_name = {name: i for i, name in enumerate(names)}
    for method, expected in candidates:
        if len(by_name) == len(names) and set(expected) == set(names):
            rows = np.asarray([by_name[name] for name in expected], dtype=np.int64)
            require(np.array_equal(observed[rows], xy), "matched cell identifiers have different centroids")
            return rows, method
    # Some historical writers reindex cells textually. Numeric IDs must match a known source encoding.
    require(not all(name.isdecimal() for name in names), "numeric cell identifiers differ from the GEF")
    by_xy = {tuple(pos): index for index, pos in enumerate(observed)}
    require(len(by_xy) == len(names) and len(set(map(tuple, xy))) == len(cells),
            "centroids cannot uniquely identify reindexed cells")
    require(all(tuple(pos) in by_xy for pos in xy), "source centroids missing in H5AD")
    return np.asarray([by_xy[tuple(pos)] for pos in xy], dtype=np.int64), "unique centroid of reindexed cells"


def stored_rows(x, pointers, rows, nvars):
    start, stop = int(rows.min()), int(rows.max()) + 1
    if stop - start > 2 * len(rows):
        return sparse.vstack([stored_rows(x, pointers, np.array([r]), nvars) for r in rows], format="csr")
    if pointers is None:
        block = sparse.csr_matrix(x[start:stop])
    else:
        ptr = pointers[start:stop + 1]
        a, b = int(ptr[0]), int(ptr[-1])
        block = sparse.csr_matrix((x["data"][a:b], x["indices"][a:b], ptr - ptr[0]),
                                  shape=(stop - start, nvars))
    return block[rows - start]


def verify(source, written, adata):
    import h5py
    with h5py.File(source, "r") as gef:
        require(all("cellBin/" + k in gef for k in ("cell", "gene", "cellExp")), "missing cellBin sparse records")
        cell_ds, gene_ds, expression = (gef["cellBin/" + k] for k in ("cell", "gene", "cellExp"))
        field_names(cell_ds, ("x", "y", "offset", "geneCount", "expCount"))
        field_names(expression, ("geneID", "count"))
        require(gene_ds.dtype.names is not None, "source gene table is not a compound dataset")
        cells = cell_ds[:]
        cols, gene_method = names_to_columns(gene_ds[:], adata)
        rows, cell_method = rows_for_cells(cells, adata)
        offsets = cells["offset"].astype(np.int64)
        sizes = cells["geneCount"].astype(np.int64)
        stops = offsets + sizes
        require(np.all(offsets >= 0) and np.all(stops <= len(expression)), "out-of-range cellExp slice")
        order = np.argsort(offsets[sizes > 0], kind="stable")
        starts = offsets[sizes > 0][order]
        ends = stops[sizes > 0][order]
        require(int(sizes.sum()) == len(expression) and
                (len(starts) == 0 or (starts[0] == 0 and np.array_equal(starts[1:], ends[:-1]))),
                "overlapping, unused or missing source cellExp records")
        x = written["X"]
        pointers = None
        if isinstance(x, h5py.Group):
            kind = strings([x.attrs.get("encoding-type", "")])[0]
            require(kind == "csr_matrix", "expected the original sparse CSR output; received " + kind)
            pointers = x["indptr"][:].astype(np.int64)
            require(len(pointers) == len(rows) + 1, "H5AD CSR row pointers differ")
        step = 1024 if pointers is not None else max(1, min(1024, 1000000 // max(1, adata.n_vars)))
        molecules = 0
        for first in range(0, len(cells), step):
            last = min(len(cells), first + step)
            a, b = offsets[first:last], stops[first:last]
            if np.array_equal(a[1:], b[:-1]):
                records = expression[int(a[0]):int(b[-1])]
            else:
                records = np.concatenate([expression[int(i):int(j)] for i, j in zip(a, b)])
            ids = records["geneID"].astype(np.int64)
            require(np.all((ids >= 0) & (ids < len(cols))), "cellExp refers to an unknown source gene")
            counts = records["count"].astype(np.int64)
            ptr = np.concatenate(([0], np.cumsum(sizes[first:last])))
            expected = sparse.csr_matrix((counts, cols[ids], ptr), shape=(last - first, adata.n_vars))
            totals = np.asarray(expected.sum(axis=1)).ravel()
            require(np.array_equal(totals, cells["expCount"][first:last]),
                    "cellExp counts disagree with source cell.expCount in rows %d through %d" % (first, last - 1))
            actual = stored_rows(x, pointers, rows[first:last], adata.n_vars)
            if actual.dtype.kind not in "ui":
                require(np.all(np.isfinite(actual.data)) and np.array_equal(actual.data, np.trunc(actual.data)),
                        "H5AD contains nonintegral or nonfinite expression counts")
            diff = actual.astype(np.int64) - expected
            diff.eliminate_zeros()
            if diff.nnz:
                i, j = (int(v[0]) for v in diff.nonzero())
                raise ValueError("Cell-bin GEF count integrity check failed for cell %s, gene %s: source cellExp count %d, H5AD count %d. Verify the GEF and select a compatible GEFpy runtime; the H5AD is withheld." %
                                 (adata.obs_names[rows[first+i]], adata.var_names[j], int(expected[i,j]), int(actual[i,j])))
            molecules += int(totals.sum())
        return dict(verified=True, source_cells=len(cells), source_genes=len(cols), output_genes=adata.n_vars,
                    source_cell_gene_records=len(expression), source_molecules=molecules,
                    cell_alignment=cell_method, gene_alignment=gene_method,
                    comparison="All persisted H5AD X entries, source cellExp counts and source per-cell expCount checked.")
