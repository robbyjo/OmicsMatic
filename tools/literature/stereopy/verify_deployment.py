"""Verify a restored interpreter using the packaged CLI and independent original-reference output."""
import argparse
import hashlib
import importlib.metadata
import json
import os
import subprocess
import sys
from pathlib import Path

import anndata
import numpy as np
import stereo

from verify_profiles import checked_equal


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1048576), b""):
            h.update(data)
    return h.hexdigest()


def verify(args):
    version = args.version
    prefix = Path(sys.prefix).resolve()
    state = json.loads((prefix / ".omicsmatic-stereopy-restore.json").read_text())
    if state["status"] != "verified":
        raise ValueError("Restore the complete declared package profile before qualification")
    profile = json.loads((prefix / "qualified-runtime.json").read_text())
    if profile["stereopy"] != version:
        raise ValueError("The restored interpreter does not contain the requested Stereopy release")
    origin = Path(stereo.__file__).resolve()
    paths = [Path(d.locate_file("")).resolve() for d in importlib.metadata.distributions()]
    if not all(prefix in p.parents for p in paths + [origin]):
        raise ValueError("A package or Stereopy source module is outside the new runtime prefix")
    command = ["java", "-jar", str(args.jar), "stereopy-convert", "--version", version,
               "--input", str(args.input), "--format", args.format, "--python", sys.executable,
               "--bin-type", args.bin_type, "--flavor", args.flavor, "--out", str(args.out)]
    if args.bin_size:
        command += ["--bin-size", str(args.bin_size)]
    if args.raw_checkpoint:
        command.append("--raw-checkpoint")
    if args.cal_qc:
        command.append("--cal-qc")
    subprocess.run(command, check=True)
    expected = anndata.read_h5ad(args.reference)
    actual = anndata.read_h5ad(args.out / "results/section.h5ad")
    for key in ["X", "obs", "var", "uns"]:
        checked_equal(getattr(expected, key), getattr(actual, key))
    for key in ["obsm", "varm", "obsp", "varp", "layers"]:
        checked_equal(dict(getattr(expected, key)), dict(getattr(actual, key)))
    if (expected.raw is None) != (actual.raw is None):
        raise ValueError("Raw matrix presence differs")
    if expected.raw is not None:
        for key in ["X", "var", "obs_names"]:
            checked_equal(getattr(expected.raw, key), getattr(actual.raw, key))
    receipt = {"stereopy": version, "python": sys.executable, "base_python": state["base_python"],
               "gefpy": profile["packages"]["gefpy"], "distribution_count": len(paths),
               "stereopy_source": str(origin), "all_distributions_inside_prefix": True,
               "runtime_profile_sha256": digest(prefix / "qualified-runtime.json"),
               "machine": os.uname().machine, "source_filename": args.input.name,
               "source_sha256": digest(args.input), "source_reference_h5ad_sha256": digest(args.reference),
               "jar_sha256": digest(args.jar), "format": args.format, "bin_type": args.bin_type,
               "bin_size": args.bin_size, "raw_checkpoint": args.raw_checkpoint,
               "cal_qc": args.cal_qc, "flavor": args.flavor, "shape": list(actual.shape),
               "nonzero": int(actual.X.count_nonzero()), "total": int(actual.X.sum(dtype=np.uint64)),
               "matrix_axes_coordinates_annotations_and_raw_equal": True}
    args.report.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["jar", "input", "reference", "out", "report"]:
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--version", required=True)
    p.add_argument("--bin-type", default="bins", choices=["bins", "cell_bins"])
    p.add_argument("--bin-size", type=int)
    p.add_argument("--cal-qc", action="store_true")
    p.add_argument("--raw-checkpoint", action="store_true")
    p.add_argument("--format", required=True, choices=["gem", "gef"])
    p.add_argument("--flavor", default="scanpy", choices=["scanpy", "seurat"])
    verify(p.parse_args())
