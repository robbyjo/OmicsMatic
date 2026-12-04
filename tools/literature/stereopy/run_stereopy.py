"""Read-GEF/read-GEM reference using unmodified, release-pinned Stereopy operations."""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path

from scipy import sparse
import numpy as np
import stereo

READERS = {
    "0.12.1": "195997df5c8f81bbe9ad50529c2867c01727eba787a31288009177780805820c",
    "1.1.0": "3c7dc4664da51d0bcbf4226acf15bdd3da1ebf35223f85a41f1379a23ee201e6",
    "1.5.1": "89999a78e0d31de711b957b769f3cf785c9d98bbd3e9765fbf9578fa1576068a",
}


def file_sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for buf in iter(lambda: stream.read(2 ** 20), b""):
            h.update(buf)
    return h.hexdigest()


def run(args):
    version = importlib.metadata.version("stereopy")
    reader_path = Path(stereo.__file__).parent / "io" / "reader.py"
    if version != args.version or file_sha256(reader_path) != READERS.get(version):
        raise ValueError("Stereopy version or original reader bytes differ from the requested release")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Reference output directory must be empty")
    ref = {"stereopy": version, "reader_sha256": READERS[version],
           "gefpy": importlib.metadata.version("gefpy"), "anndata": importlib.metadata.version("anndata"),
           "numpy": np.__version__, "input_sha256": file_sha256(args.input), "format": args.format,
           "bin_type": args.bin_type, "bin_size_argument": args.bin_size, "raw_checkpoint": args.raw_checkpoint,
           "qc": args.qc, "flavor": args.flavor}
    kw = {"bin_type": args.bin_type}
    if args.bin_size is not None:
        if args.bin_size < 1 or args.bin_type == "cell_bins":
            raise ValueError("Supply a positive bin size only for regular tissue bins")
        kw["bin_size"] = args.bin_size
    opener = stereo.io.read_gef if args.format == "gef" else stereo.io.read_gem
    data = opener(str(args.input.resolve()), **kw)
    if args.qc:
        data.tl.cal_qc()
    if args.raw_checkpoint:
        data.tl.raw_checkpoint()
    adata = stereo.io.stereo_to_anndata(data, flavor=args.flavor)
    adata.write_h5ad(out / "section.h5ad", compression="gzip")
    x = adata.X
    ref.update({"shape": list(adata.shape), "matrix_format": x.getformat() if sparse.issparse(x) else "dense",
                "nonzero_entries": int(x.count_nonzero()) if sparse.issparse(x) else int(np.count_nonzero(x)),
                "molecule_total": int(x.sum(dtype=np.uint64)),
                "spatial_shape": list(adata.obsm["spatial"].shape) if "spatial" in adata.obsm else None,
                "raw_present": adata.raw is not None,
                "spot_id_sha256_utf8_lf": hashlib.sha256("\n".join(adata.obs_names).encode()).hexdigest(),
                "gene_id_sha256_utf8_lf": hashlib.sha256("\n".join(adata.var_names).encode()).hexdigest()})
    (out / "source.json").write_text(json.dumps(ref, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--format", choices=["gef", "gem"], required=True)
    parser.add_argument("--version", choices=list(READERS), required=True)
    parser.add_argument("--bin-size", type=int)
    parser.add_argument("--bin-type", choices=["bins", "cell_bins"], default="bins")
    parser.add_argument("--flavor", choices=["scanpy", "seurat"], default="scanpy")
    parser.add_argument("--qc", action="store_true")
    parser.add_argument("--raw-checkpoint", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
