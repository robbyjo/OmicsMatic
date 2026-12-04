"""Original, version-checked Stereopy readers and AnnData conversion."""
import argparse
import json
import platform
import sys
import traceback
import warnings
try:
    from importlib.metadata import PackageNotFoundError, version
except ImportError:
    from importlib_metadata import PackageNotFoundError, version
from pathlib import Path


def installed(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return None


def tissue_gene_axis(source, written, bin_size, release):
    """Check the persisted primary feature index against the requested physical BGEF bin."""
    import h5py

    def decode(value):
        return value.decode("utf-8").rstrip("\0") if isinstance(value, bytes) else str(value)

    key = "geneExp/bin%d/gene" % bin_size
    with h5py.File(source, "r") as gef:
        if key not in gef:
            return dict(verified=False, source_dataset=key,
                        reason="Requested bin has no stored gene table. The original reader generated the bin.")
        genes = gef[key]
        fields = genes.dtype.names or ()
        if "gene" in fields:
            candidates = ["gene"]
        elif "geneID" in fields and "geneName" in fields:
            # With the historical reader defaults, a nonempty first ID selects the ID axis.
            # The 0.12.1 API exposes only the single axis provided by its GEFpy reader.
            have_ids = len(genes) > 0 and bool(decode(genes[0]["geneID"]))
            candidates = ["geneID"] if have_ids else ["geneName"]
            if release == "0.12.1" and have_ids:
                candidates.append("geneName")
        else:
            raise ValueError("Tissue-bin GEF gene-axis check failed: unsupported fields in " + key)
        var = written["var"]
        index = var[decode(var.attrs["_index"])]
        if isinstance(index, h5py.Group):
            categories = [decode(v) for v in index["categories"][:]]
            observed = [categories[int(i)] if i >= 0 else None for i in index["codes"][:]]
        else:
            observed = [decode(v) for v in index[:]]
        for field in candidates:
            expected = [decode(v) for v in genes[field]]
            if observed == expected:
                return dict(verified=True, source_dataset=key, source_field=field, genes=len(expected),
                            comparison="Every ordered stored primary feature identifier matched.")
        raise ValueError("Tissue-bin GEF gene-axis check failed: the H5AD primary feature index differs "
                         "from %s (%s). Select a compatible GEFpy runtime; the H5AD is withheld." %
                         (key, ", ".join(candidates)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--format", choices=("gem", "gef"), required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--bin-type", required=True)
    parser.add_argument("--bin-size", type=int, required=True)
    parser.add_argument("--cal-qc", action="store_true")
    parser.add_argument("--flavor", choices=("scanpy", "seurat"), default="scanpy")
    parser.add_argument("--raw-checkpoint", action="store_true")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if installed("stereopy") != args.version:
        print("Select a Python environment with stereopy==%s (found %s)." %
              (args.version, installed("stereopy")), file=sys.stderr)
        return 3
    try:
        import stereo as st
        import h5py
        if args.format == "gef":
            if args.bin_type == "cell_bins":
                from gefpy.cgef_reader_cy import CgefR  # validates the segmented-cell reader import
            else:
                from gefpy.bgef_reader_cy import BgefR  # validates the tissue-bin reader import
    except (ImportError, OSError) as exc:
        print("The Stereopy runtime or its native libraries could not load: %s" % exc, file=sys.stderr)
        return 3
    details = dict(stereopy_version=args.version, python_version=platform.python_version(),
                   packages={n: installed(n) for n in ("gefpy", "anndata", "numpy", "pandas", "scipy", "h5py")},
                   input_format=args.format, bin_type=args.bin_type, raw_checkpoint=args.raw_checkpoint,
                   cal_qc=args.cal_qc, flavor=args.flavor, reindex=False)
    details["bin_size_argument"] = args.bin_size
    if args.bin_type == "bins":
        details["bin_size"] = args.bin_size
    reader = st.io.read_gef if args.format == "gef" else st.io.read_gem
    options = dict(file_path=args.input, bin_type=args.bin_type, bin_size=args.bin_size)
    # Keep the release defaults for IDs, coordinate origin, and sparse expression.
    with warnings.catch_warnings(record=True) as issued:
        warnings.simplefilter("default")
        expr = reader(**options)
        if args.cal_qc:
            expr.tl.cal_qc()
        if args.raw_checkpoint:
            expr.tl.raw_checkpoint()
        adata = st.io.stereo_to_anndata(expr, flavor=args.flavor)
        out = args.out / "section.h5ad"
        adata.write_h5ad(str(out))
        details.update(n_obs=int(adata.n_obs), n_vars=int(adata.n_vars), x_dtype=str(adata.X.dtype),
                       obs_columns=list(adata.obs.columns), var_columns=list(adata.var.columns),
                       obsm_keys=list(adata.obsm), raw_present=adata.raw is not None)
        with h5py.File(out, "r") as f:
            x = f["X"]
            stored_shape = tuple(x.attrs["shape"]) if isinstance(x, h5py.Group) else x.shape
            if args.format == "gef" and args.bin_type == "cell_bins":
                from stereopy_cell_counts import verify
                details["cell_count_integrity"] = verify(args.input, f, adata)
            elif args.format == "gef":
                details["tissue_gene_axis_integrity"] = tissue_gene_axis(args.input, f, args.bin_size, args.version)
            if stored_shape != adata.shape:
                raise ValueError("Written H5AD expression shape differs from the converted AnnData.")
        details["warnings"] = list(dict.fromkeys(str(item.message) for item in issued))
    if details["warnings"]:
        (args.out / "WARNINGS.md").write_text("# Stereopy runtime warnings\n\n" +
            "\n".join("- " + line for line in details["warnings"]) + "\n", encoding="utf-8")
    (args.out / "runtime.json").write_text(json.dumps(details, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        traceback.print_exc()
        sys.exit(2)
