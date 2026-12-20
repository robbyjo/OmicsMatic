"""AnnData axis operations for the OmicsMatic command-line interface."""
import gzip
import hashlib
import json
import sys
import tempfile
import warnings
from pathlib import Path


def shape(node):
    return node.shape if hasattr(node, "shape") else tuple(node.attrs["shape"])


def encoding(node):
    value = node.attrs.get("encoding-type", node.attrs.get("h5sparse_format", ""))
    return value.decode() if isinstance(value, bytes) else value


def compressed_axis(node):
    if isinstance(node, h5py.Dataset):
        return None
    fmt = encoding(node)
    if fmt in ("csr", "csr_matrix"):
        return 0
    if fmt in ("csc", "csc_matrix"):
        return 1
    raise ValueError(f"Unsupported matrix encoding {fmt} at {node.name}")


def placeholder(parent, key, source):
    rows, cols = shape(source)
    axis = compressed_axis(source)
    dtype = source.dtype if axis is None else source["data"].dtype
    group = parent.create_group(key)
    fmt = "csc_matrix" if axis == 1 else "csr_matrix"
    group.attrs.update({"encoding-type": fmt, "encoding-version": "0.1.0", "shape": (rows, cols)})
    group.create_dataset("data", shape=(0,), dtype=dtype)
    index_dtype = np.int64 if max(rows, cols) > np.iinfo(np.int32).max else np.int32
    group.create_dataset("indices", shape=(0,), dtype=index_dtype)
    group.create_dataset("indptr", shape=((cols if axis == 1 else rows) + 1,), dtype=index_dtype, fillvalue=0)


def metadata(path, temp):
    # Let each installed AnnData release read and slice its own annotation encodings.
    # Empty sparse stand-ins supply matrix shapes without loading expression values.
    with tempfile.TemporaryDirectory(dir=temp) as td:
        stub = Path(td) / "annotations.h5ad"
        with h5py.File(path, "r") as src, h5py.File(stub, "w") as dst:
            dst.attrs.update(src.attrs)
            for key, obj in src.items():
                if key == "X":
                    placeholder(dst, key, obj)
                elif key in ("raw", "layers") and isinstance(obj, h5py.Group):
                    sub = dst.create_group(key)
                    sub.attrs.update(obj.attrs)
                    for name, member in obj.items():
                        if key == "layers" or name == "X":
                            placeholder(sub, name, member)
                        else:
                            sub[name] = h5py.ExternalLink(str(path), member.name)
                else:
                    dst[key] = h5py.ExternalLink(str(path), obj.name)
        return ad.read_h5ad(stub)


def axis_ids(path, names):
    if path is None:
        return np.arange(len(names), dtype=np.int64)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline=None) as ids:
        requested = [line.rstrip("\r\n") for line in ids]
    if any(v == "" for v in requested) or len(set(requested)) != len(requested):
        raise ValueError(f"Blank or repeated selection ID in {path}")
    if not names.is_unique:
        raise ValueError(f"The source index is not unique for ID selection using {path}")
    pos = names.get_indexer(requested)
    if (pos < 0).any():
        raise ValueError(f"ID not found in the selected axis: {requested[int(np.flatnonzero(pos < 0)[0])]}")
    return pos


def consecutive_blocks(indices, limit):
    offset = 0
    while offset < len(indices):
        end = offset + 1
        while end < len(indices) and end-offset < limit and indices[end] == indices[end-1] + 1:
            end += 1
        yield offset, int(indices[offset]), int(indices[end-1]) + 1
        offset = end


def stream_matrix(source, dest, key, rows, cols, size, transpose, output_dtype, sort=False):
    if key in dest:
        del dest[key]
    parent, _, name = key.rpartition("/")
    dest = dest[parent] if parent else dest
    axis = compressed_axis(source)
    out_shape = (len(cols), len(rows)) if transpose else (len(rows), len(cols))
    if axis is None:
        target = dest.create_dataset(name, shape=out_shape, dtype=output_dtype)
        target.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
        for offset, start, stop in consecutive_blocks(rows, size):
            values = source[start:stop, :][:, cols].astype(output_dtype, copy=False)
            if transpose:
                target[:, offset:offset + len(values)] = values.T
            else:
                target[offset:offset + len(values)] = values
        return
    # Read along the source's compressed dimension, including when the output is transposed.
    major, minor = (rows, cols) if axis == 0 else (cols, rows)
    src_shape = shape(source)
    output_csr = (axis == 0) != transpose
    result = dest.create_group(name)
    result.attrs.update({"encoding-type": "csr_matrix" if output_csr else "csc_matrix",
                         "encoding-version": "0.1.0", "shape": out_shape})
    data = result.create_dataset("data", shape=(0,), maxshape=(None,), dtype=output_dtype)
    largest = max(*out_shape, source["data"].shape[0])
    index_dtype = np.int64 if largest > np.iinfo(np.int32).max else np.int32
    indices = result.create_dataset("indices", shape=(0,), maxshape=(None,), dtype=index_dtype)
    pointers = result.create_dataset("indptr", shape=(len(major)+1,), dtype=index_dtype, fillvalue=0)
    count = 0
    for offset, start, stop in consecutive_blocks(major, size):
        ptr = source["indptr"][start:stop+1].astype(np.int64)
        first, last = int(ptr[0]), int(ptr[-1])
        triple = (source["data"][first:last], source["indices"][first:last], ptr-first)
        if axis == 0:
            block = sp.csr_matrix(triple, shape=(stop-start, src_shape[1]))[:, minor]
        else:
            block = sp.csc_matrix(triple, shape=(src_shape[0], stop-start))[minor, :]
        if sort:
            block.sort_indices()
        end = count + block.nnz
        data.resize((end,))
        indices.resize((end,))
        if end > count:
            data[count:end] = block.data.astype(output_dtype, copy=False)
            indices[count:end] = block.indices
        pointers[offset+1:offset+stop-start+1] = count + block.indptr[1:].astype(np.int64)
        count = end


def reorient_sparse(source, dest, key, block_size, directory):
    """Change sparse encoding without materializing the full expression matrix in RAM."""
    if key in dest:
        del dest[key]
    rows, cols = shape(source)
    source_axis = compressed_axis(source)
    major, minor = (rows, cols) if source_axis == 0 else (cols, rows)
    count = len(source["data"])
    g = dest.create_group(key)
    fmt = "csc_matrix" if source_axis == 0 else "csr_matrix"
    g.attrs.update({"encoding-type": fmt, "encoding-version": "0.1.0", "shape": (rows, cols)})
    index_dtype = source["indices"].dtype
    new_indices = g.create_dataset("indices", shape=(count,), dtype=index_dtype)
    new_values = g.create_dataset("data", shape=(count,), dtype=source["data"].dtype)
    # Counts and write cursors scale with the target axis. Payload buffers are disk-backed.
    totals = np.zeros(minor, dtype=np.int64)
    stride = 1024 * 1024
    for start in range(0, count, stride):
        np.add.at(totals, source["indices"][start:start+stride], 1)
    pointers = np.r_[0, np.cumsum(totals)]
    g.create_dataset("indptr", data=pointers.astype(index_dtype))
    if not count:
        return
    cursor = pointers[:-1].copy()
    with tempfile.TemporaryDirectory(dir=directory) as td:
        ix = np.memmap(Path(td) / "indices", mode="w+", shape=(count,), dtype=index_dtype)
        values = np.memmap(Path(td) / "values", mode="w+", shape=(count,), dtype=new_values.dtype)
        try:
            for start in range(0, major, block_size):
                stop = min(major, start + block_size)
                old = source["indptr"][start:stop+1].astype(np.int64)
                lo, hi = int(old[0]), int(old[-1])
                if hi == lo:
                    continue
                indices = source["indices"][lo:hi]
                order = np.argsort(indices, kind="stable")
                keys, first, sizes = np.unique(indices[order], return_index=True, return_counts=True)
                targets = np.arange(hi-lo) + np.repeat(cursor[keys] - first, sizes)
                ix[targets] = np.repeat(np.arange(start, stop), np.diff(old))[order]
                values[targets] = source["data"][lo:hi][order]
                cursor[keys] += sizes
            if not np.array_equal(cursor, pointers[1:]):
                raise ValueError("Sparse conversion wrote an unexpected number of entries")
            for start in range(0, count, stride):
                new_indices[start:start+stride] = ix[start:start+stride]
                new_values[start:start+stride] = values[start:start+stride]
        finally:
            del ix, values


def write_selected(source, dest, key, rows, cols, step, transpose, dtype, directory, sort=False):
    axis = compressed_axis(source)
    # Older AnnData releases can select CSR again when transposing a CSR matrix.
    # The installed release has already serialized its empty annotated selection at key.
    if axis is not None and (axis ^ int(transpose)) != compressed_axis(dest[key]):
        with tempfile.TemporaryDirectory(dir=directory) as td:
            with h5py.File(Path(td) / "major-order.h5", "w") as tmp:
                stream_matrix(source, tmp, "X", rows, cols, step, transpose, dtype)
                reorient_sparse(tmp["X"], dest, key, step, td)
    else:
        stream_matrix(source, dest, key, rows, cols, step, transpose, dtype, sort)


def names_hash(index):
    h = hashlib.sha256()
    for name in index:
        raw = str(name).encode()
        h.update(len(raw).to_bytes(8, "big"))
        h.update(raw)
    return h.hexdigest()


def describe(data):
    return {"n_obs": data.n_obs, "n_vars": data.n_vars, "obs_names_sha256": names_hash(data.obs_names),
            "var_names_sha256": names_hash(data.var_names), "has_raw": data.raw is not None,
            "slots": {k: sorted(getattr(data, k).keys()) for k in
                      ("obs", "var", "obsm", "varm", "uns", "obsp", "varp", "layers")}}


def subset(cfg, outdir, output):
    path = Path(cfg["input"]).resolve()
    step = cfg.get("chunk-size")
    original = metadata(path, outdir) if step else ad.read_h5ad(path)
    if cfg["use-raw"] and original.raw is None:
        raise ValueError("The requested raw slot is absent; supply a file with raw counts or omit --use-raw")
    source = original.raw.to_adata() if cfg["use-raw"] else original
    rows = axis_ids(cfg.get("cells"), source.obs_names)
    cols = axis_ids(cfg.get("genes"), source.var_names)
    if cfg["p021-autosomal"]:
        var = source.var
        cols = np.flatnonzero(var["gene_type"].eq("protein_coding") & ~var["gene_chrom"].isin(["MT", "X", "Y"]))
    paired = cfg["operation"] == "pge-dlpfc"
    if paired:
        with h5py.File(path, "r") as src:
            if "X" not in src or compressed_axis(src["X"]) != 0:
                raise ValueError("Supply a CSR X matrix with the original log-expression values")
            if "raw/X" in src and compressed_axis(src["raw/X"]) != 0:
                raise ValueError("Supply CSR raw.X or an input without raw")
        if not source.var_names.is_unique or not source.obs_names.is_unique:
            raise ValueError("Supply unique observation and feature labels")
        if not len(cols) or not len(rows):
            raise ValueError("Check the P021 annotations and original dimensions. No observations or genes remain")
        if "Source" not in source.obs or source.obs["Source"].isna().any():
            raise ValueError("Supply a nonmissing Source batch label for every observation")
        if "protein_coding" in var and not var["protein_coding"].iloc[cols].astype(bool).all():
            raise ValueError("Resolve conflicting protein_coding and gene_type annotations first")
        if source.raw is not None and not source.raw.var_names.equals(source.var_names):
            raise ValueError("Align raw and X feature names in identical order before applying the shared mask")
    selected = source[rows, cols].copy()
    if paired and source.raw is not None:
        # Ordinary variable slicing preserves the raw axis. This profile applies the same positional mask twice.
        selected.raw = ad.AnnData(X=source.raw.X[:, cols], obs=selected.obs.copy(),
                                  var=source.raw.var.iloc[cols].copy(),
                                  varm={key: value.iloc[cols].copy() if isinstance(value, pd.DataFrame)
                                        else value[cols].copy() for key, value in source.raw.varm.items()})
    if cfg["transpose"]:
        selected = selected.T
    selected.write_h5ad(output)
    if step:
        with h5py.File(path, "r") as src, h5py.File(output, "r+") as dst:
            main = "raw/X" if cfg["use-raw"] else "X"
            if main in src:
                write_selected(src[main], dst, "X", rows, cols, step, cfg["transpose"], selected.X.dtype, outdir, sort=paired)
            for name in selected.layers:
                member = "layers/" + name
                write_selected(src[member], dst, member, rows, cols, step, cfg["transpose"], selected.layers[name].dtype, outdir)
            if selected.raw is not None:
                if cfg["transpose"] or cfg["use-raw"]:
                    raise ValueError("Installed AnnData retained raw after changing axes; check this release")
                all_raw = cols if paired else np.arange(original.raw.n_vars, dtype=np.int64)
                write_selected(src["raw/X"], dst, "raw/X", rows, all_raw, step, False, selected.raw.X.dtype, outdir, sort=paired)
    return selected, {"source_dimensions": list(original.shape), "chunk_size": step,
                      "transposed": cfg["transpose"], "selected_from_raw": cfg["use-raw"],
                      "p021_autosomal": cfg["p021-autosomal"]}


def align(cfg, outdir, output):
    query = ad.read_h5ad(cfg["input"])
    # Only the atlas variable index is needed. A backed read also loads other slots.
    with h5py.File(cfg["reference"], "r") as ref:
        var = ref["var"]
        if not isinstance(var, h5py.Group):
            atlas = ad.read_h5ad(cfg["reference"], backed="r")
            try:
                genes = atlas.var_names.copy()
            finally:
                atlas.file.close()
        else:
            field = var.attrs.get("_index", "_index")
            key = field.decode() if isinstance(field, bytes) else field
            column = var[key]
            if isinstance(column, h5py.Dataset) and h5py.check_string_dtype(column.dtype):
                genes = pd.Index(column.asstr()[:])
            else:
                genes = metadata(Path(cfg["reference"]).resolve(), outdir).var_names
    query.var_names_make_unique()
    shared = query[:, query.var_names.isin(genes)]
    missing = np.setdiff1d(genes, shared.var_names)
    zeros = sp.csr_matrix((query.n_obs, len(missing)), dtype=query.X.dtype)
    values = sp.hstack((sp.csr_matrix(shared.X), zeros), format="csr")
    names = shared.var_names.tolist() + missing.tolist()
    var = pd.DataFrame({"symbol": names}, index=names)
    combined = ad.AnnData(X=values, obs=query.obs.copy(), var=var, obsm=query.obsm.copy())
    selected = combined[:, genes].copy()
    selected.write_h5ad(output)
    return selected, {"query_features": query.n_vars, "shared_features": shared.n_vars,
                      "zero_filled_unique_features": len(missing), "reference_positions": len(genes)}


def run(cfg, outdir):
    from importlib.metadata import version
    release = version("anndata")
    if cfg.get("expected-version") and cfg["expected-version"] != release:
        raise ImportError(f"Expected anndata {cfg['expected-version']}, found {release}")
    output = outdir / "data.h5ad"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("default")
        if cfg["operation"] == "pge-dlpfc":
            with h5py.File(cfg["input"], "r") as src:
                if "raw/X" not in src:
                    warnings.warn("Raw counts are absent. Only X will be filtered. Supply aligned raw.X to retain counts.")
        command = align if cfg["operation"] == "align-reference-original" else subset
        result, details = command(cfg, outdir, output)
        expected = describe(result)
        loaded = metadata(output, outdir) if cfg.get("chunk-size") else ad.read_h5ad(output)
        if cfg["operation"] == "pge-dlpfc" and loaded.raw is not None and not loaded.raw.var_names.equals(loaded.var_names):
            raise ValueError("Raw and X axes differ after writing")
        if describe(loaded) != expected:
            raise ValueError("Output readback differs in axes or annotations")
        with h5py.File(output, "r") as f:
            for k in ["X", *["layers/" + n for n in result.layers]]:
                if k in f and tuple(shape(f[k])) != result.shape:
                    raise ValueError("Incorrect matrix dimensions after writing " + k)
            if result.raw is not None and tuple(shape(f["raw/X"])) != result.raw.shape:
                raise ValueError("Incorrect raw matrix dimensions after writing")
    report = {"operation": cfg["operation"], "version": release, "output": expected, "selection": details,
              "warnings": list(dict.fromkeys(str(w.message) for w in caught)), "write_read_verified": True}
    (outdir / "summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    try:
        import anndata as ad
        import h5py
        import numpy as np
        import pandas as pd
        from scipy import sparse as sp
        run(json.loads(Path(sys.argv[1]).read_text(encoding="utf8")), Path(sys.argv[2]))
    except ImportError as e:
        print(f"AnnData dependency unavailable. {e}. Supply --python with the requested anndata release and dependencies.", file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print(f"AnnData operation failed ({type(e).__name__}): {e}", file=sys.stderr)
        sys.exit(2)
