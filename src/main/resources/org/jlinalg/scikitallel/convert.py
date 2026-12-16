"""Write a local VCF into HDF5 using the original scikit-allel 1.2.1 reader."""
import argparse
import json
from pathlib import Path
import platform
import re
import sys
import warnings


def roster(path, available):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        names = [line.rstrip("\r\n") for line in stream]
    if not names or any(not name or "\t" in name for name in names) or len(set(names)) != len(names):
        raise ValueError("--samples must contain one unique, nonempty sample name per line, without a header")
    missing = set(names).difference(available)
    if missing:
        raise ValueError("Sample names absent from the VCF header: " + ", ".join(sorted(missing)[:10]))
    return names


def arguments():
    parser = argparse.ArgumentParser()
    for key in ("vcf", "out"):
        parser.add_argument("--" + key, required=True)
    for key in ("samples", "fields", "numbers", "types", "compression", "region", "group"):
        parser.add_argument("--" + key)
    for key in ("chunk-length", "chunk-width", "buffer-size", "alt-number"):
        parser.add_argument("--" + key, type=int)
    return parser.parse_args()


def main():
    args = arguments()
    try:
        import allel
        import h5py
        import numpy
    except (ImportError, OSError, AttributeError, ValueError) as exc:
        print("Install compatible scikit-allel 1.2.1, NumPy and h5py in the --python environment: " + str(exc))
        return 3
    if allel.__version__ != "1.2.1":
        print("Found scikit-allel " + str(allel.__version__) + ". Supply --python for scikit-allel 1.2.1.")
        return 3
    options = {}
    if args.samples:
        options["samples"] = roster(args.samples, allel.read_vcf_headers(args.vcf).samples)
    if args.fields:
        fields = args.fields.split(",")
        if any(not f or f.strip() != f for f in fields) or len(fields) != len(set(fields)):
            raise ValueError("--fields must list distinct comma-separated VCF fields")
        options["fields"] = fields
    if args.types:
        types = {}
        for item in args.types.split(","):
            f, sep, dtype = item.partition("=")
            if not sep or not f or f in types:
                raise ValueError("Use --types FIELD=DTYPE with distinct field names")
            if not re.fullmatch(r"(?:u?int(?:8|16|32|64)|float(?:16|32|64)|[iu][1248]|f[248]|S[1-9][0-9]{0,3}|bool|object)", dtype):
                raise ValueError("Unsupported --types dtype " + dtype + ". Use a NumPy integer, float, bool, object or fixed byte string such as S60")
            types[f] = dtype if dtype.startswith("S") else numpy.dtype(dtype).type
        options["types"] = types
    if args.compression:
        if args.compression not in ("gzip", "none"):
            raise ValueError("--compression must be gzip or none")
        options["compression"] = "gzip" if args.compression == "gzip" else None
        if args.compression == "none":
            options["compression_opts"] = None
    if args.numbers:
        numbers = {}
        for item in args.numbers.split(","):
            f, sep, n = item.partition("=")
            if not sep or not f or f in numbers or not re.fullmatch(r"[1-9][0-9]*", n):
                raise ValueError("Use --numbers FIELD=COUNT with distinct fields and positive integer counts")
            numbers[f] = int(n)
        options["numbers"] = numbers
    if args.group:
        group = args.group.strip("/")
        if group and any(not part or part in (".", "..") for part in group.split("/")):
            raise ValueError("Use an HDF5 group path with named components")
        options["group"] = "/" + group
    if args.region:
        region = re.fullmatch(r"([^:\s]+)(?::([1-9][0-9]*)-([1-9][0-9]*))?", args.region)
        if not region or (region.group(2) and int(region.group(2)) > int(region.group(3))):
            raise ValueError("Use --region CHR or CHR:START-END with 1-based inclusive coordinates")
        options["region"] = args.region
    for name in ("chunk_length", "chunk_width", "buffer_size", "alt_number"):
        value = getattr(args, name)
        if value is not None:
            if value < 1:
                raise ValueError(name + " must be positive")
            options[name] = value
    dest = Path(args.out) / "genotypes.h5"
    if dest.exists():
        raise ValueError("Use a new output directory")
    # Python warnings can contain line-by-line parse issues. Retain the first occurrence of each source location.
    warnings.simplefilter("once")
    def report_warning(message, category, filename, lineno, file=None, line=None):
        print("WARNING. " + category.__name__ + ": " + str(message), flush=True)
    warnings.showwarning = report_warning
    allel.vcf_to_hdf5(args.vcf, str(dest), **options)
    datasets = {}
    if dest.exists():
        with h5py.File(str(dest), "r") as hdf:
            def record(name, obj):
                if isinstance(obj, h5py.Dataset):
                    datasets[name] = {"shape": list(obj.shape), "dtype": str(obj.dtype),
                                      "chunks": obj.chunks, "compression": obj.compression}
            hdf.visititems(record)
    else:
        print("WARNING. The original converter produced no HDF5 file. Verify that the VCF contains variants in the requested region.")
    provenance = {"scikit_allel_version": allel.__version__, "numpy_version": numpy.__version__,
                  "h5py_version": h5py.__version__, "hdf5_version": h5py.version.hdf5_version,
                  "python_version": platform.python_version(), "hdf5_created": dest.exists(), "datasets": datasets}
    with (Path(args.out) / "runtime.json").open("w", encoding="utf-8") as stream:
        json.dump(provenance, stream, indent=2, sort_keys=True)
        stream.write("\n")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, TypeError, RuntimeError, KeyError, IndexError, AssertionError, OverflowError) as exc:
        print("Original scikit-allel conversion failed: " + str(exc))
        sys.exit(2)
