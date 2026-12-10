"""Run the authenticated DeepRVAT BGEN conversion from the paper deposit or its v1.0.0 release."""
import argparse
import ast
import hashlib
import json
import logging
import os
import sys
from importlib import metadata
from pathlib import Path
from typing import Optional, Tuple

SOURCE_SHA = "ffc2efb78aa7be0ad3c9ac171ec02af8be672e95e2e2c1b52d205a4abe8e31b4"
JULY_SHA = "b5e6e4f2812317fe9736233af6e6d279d1a98aec1574fb05043e6ff789aa818c"
JULY_DOI = "10.5281/zenodo.12742874"
SOURCE_COMMIT = "f0a2e2535e32128b67c97b48b48082e6f344a173"


def sha(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def fingerprint(path):
    if path.is_file():
        return {"sha256": sha(path), "bytes": path.stat().st_size, "files": 1}
    if not path.is_dir():
        raise FileNotFoundError(path)
    digest = hashlib.sha256()
    size = count = 0
    for folder, dirs, names in os.walk(path):
        dirs.sort()
        if any((Path(folder) / d).is_symlink() for d in dirs):
            raise ValueError("Use a materialized Zarr directory, including all chunks")
        for name in sorted(names):
            entry = Path(folder) / name
            if not entry.is_file() or entry.is_symlink():
                raise ValueError("Use regular files in the Zarr input: " + str(entry))
            relative = entry.relative_to(path).as_posix().encode("utf-8")
            digest.update(relative + b"\0" + bytes.fromhex(sha(entry)))
            size += entry.stat().st_size
            count += 1
    return {"sha256": digest.hexdigest(), "bytes": size, "files": count}


def validate_array(path):
    meta = path / ".zarray"
    if not meta.is_file():
        raise FileNotFoundError("Restore the Zarr v2 array metadata and chunks at " + str(path))
    array = json.loads(meta.read_bytes())
    if array.get("zarr_format") != 2:
        raise ValueError("The release reads Zarr v2 arrays: " + str(path))
    # Object IDs saved with VLenUTF8 are valid. Pickled object arrays are unnecessary here.
    for codec in [array.get("compressor"), *(array.get("filters") or [])]:
        if codec and codec.get("id", "").lower() == "pickle":
            raise ValueError("Use numeric or UTF-8 sample and phenotype arrays without pickle serialization")


def run(args):
    source = args.source.read_bytes()
    source_hash = hashlib.sha256(source).hexdigest()
    if source_hash not in {SOURCE_SHA, JULY_SHA}:
        raise ValueError(f"Restore associate.py from the paper deposit {JULY_DOI} or commit {SOURCE_COMMIT}")
    joint_layout = source_hash == JULY_SHA
    try:
        import numpy as np
        import pandas as pd
        import pyarrow
        import pyranges as pr
        import zarr
        from bgen import BgenWriter
        from tqdm import trange
    except (ImportError, OSError) as exc:
        print("Install the conversion dependencies in ZARR.md and select that environment with --python. " + str(exc),
              file=sys.stderr)
        return 3
    versions = {k: metadata.version(k) for k in ("numpy", "pandas", "pyarrow", "pyranges", "zarr", "bgen", "tqdm", "numcodecs")}
    if versions["zarr"].split(".")[0] != "2" or versions["bgen"] not in {"1.6.1", "1.6.3", "1.11.0"}:
        print("Select Zarr 2 and a validated Python bgen version (1.6.1, 1.6.3 or 1.11.0) with --python.", file=sys.stderr)
        return 3
    xy = {key: args.xy / (key + ".zarr") for key in ("sample_ids", "x", "y")}
    for path in [args.burdens, args.samples, *xy.values()]:
        validate_array(path)
    files = {"burdens": args.burdens, "genes": args.genes, "burden_samples": args.samples,
             "gene_metadata": args.metadata, "gtf": args.gtf, **{"xy_" + k: p for k, p in xy.items()}}
    hashes = {key: fingerprint(path) for key, path in files.items()}
    dimensions = zarr.open_array(str(args.burdens), mode="r").shape
    if len(dimensions) != 3 or min(dimensions) < 1:
        raise ValueError("Supply a nonempty sample by gene by repeat burden array")
    mean = args.repeat == "mean"
    repeat = -1 if mean else int(args.repeat)
    if not mean and not -dimensions[2] <= repeat < dimensions[2]:
        raise ValueError("The requested repeat is outside the burden array")

    if joint_layout:
        if not mean and repeat < 0:
            raise ValueError("The July paper release requires a nonnegative repeat index or mean")
        for supplied, name in ((args.burdens, "burdens.zarr"), (args.genes, "genes.npy"),
                               (args.samples, "sample_ids.zarr")):
            entry = args.xy / name
            if not entry.exists() or not supplied.samefile(entry):
                raise ValueError("The July release reads a single aligned burden and phenotype directory. "
                                 "Place burdens.zarr, genes.npy, sample_ids.zarr, x.zarr and y.zarr together, "
                                 "pass this directory as --xy, and select its named members as the inputs.")

    # Keep only the original, digest-verified function. The rest of associate.py imports the training stack.
    definitions = [n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef) and n.name == "make_regenie_input_"]
    if len(definitions) != 1 or definitions[0].decorator_list:
        raise ValueError("Unexpected conversion function in the release")
    namespace = dict(Path=Path, Optional=Optional, Tuple=Tuple, logging=logging, logger=logging.getLogger("DeepRVAT"),
                     zarr=zarr, pd=pd, np=np, pr=pr, trange=trange, BgenWriter=BgenWriter)
    exec(compile(ast.Module(body=definitions, type_ignores=[]), "DeepRVAT-v1.0.0/associate.py", "exec"), namespace)
    output = Path.cwd()
    options = dict(debug=False, skip_covariates=True, skip_phenotypes=True, skip_burdens=False,
                   repeat=repeat, average_repeats=mean, phenotype=(("xy", None, args.xy),),
                   sample_file=output / "pseudovariants.sample", covariate_file=None,
                   phenotype_file=None, bgen=output / "pseudovariants.bgen", gtf=args.gtf)
    if joint_layout:
        options.update(skip_samples=False, gene_file=args.metadata)
    else:
        options.update(burdens_genes_samples=(args.burdens, args.genes, args.samples),
                       gene_metadata_file=args.metadata)
    namespace["make_regenie_input_"](**options)
    for key, path in files.items():
        if hashes[key] != fingerprint(path):
            raise ValueError("Input changed during conversion: " + key)
    outputs = {p.name: sha(p) for p in sorted(output.glob("pseudovariants.*")) if p.is_file()}
    info = {"source_commit": None if joint_layout else SOURCE_COMMIT,
            "source_doi": JULY_DOI if joint_layout else None,
            "input_layout": "joint burden and phenotype directory" if joint_layout else "separate burden and phenotype inputs",
            "associate_py_sha256": source_hash, "function": "make_regenie_input_",
            "python": sys.version.split()[0], "versions": versions, "samples": dimensions[0], "genes": dimensions[1],
            "repeats": dimensions[2], "repeat_selection": args.repeat, "inputs": hashes, "output_sha256": outputs,
            "impairment_allele": "A (first)", "other_allele": "C", "position_rule": "PyRanges End minus Start"}
    (output / "conversion.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "burdens", "genes", "samples", "metadata", "gtf", "xy"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--repeat", required=True)
    arguments = parser.parse_args()
    try:
        sys.exit(run(arguments))
    except FileNotFoundError as exc:
        print("Restore the required input or Zarr member: " + str(exc), file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(type(exc).__name__ + ": " + str(exc), file=sys.stderr)
        sys.exit(2)
