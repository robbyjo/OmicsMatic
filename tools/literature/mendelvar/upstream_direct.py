"""Invoke the pinned original scientific function directly for independent validation."""
import argparse
import hashlib
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess


def direct(source, reference, intervals, output):
    if hashlib.sha256(source.read_bytes()).hexdigest() != "1edd23fe19ccf53cdb1568bf47162db24aa1ccac3d1fe745b26f2d97afb78772":
        raise ValueError("Unexpected upstream overlap source")
    spec = importlib.util.spec_from_file_location("upstream_mendelvar_overlap", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    reference = str(reference.resolve()) + os.sep
    output.mkdir()
    shutil.copyfile(intervals, output / "original.bed")
    os.chdir(output)
    with open("original.bed.gz", "wb") as compressed:
        subprocess.run(["bgzip", "-c", "original.bed"], stdout=compressed, check=True)
    with open("direct.log", "w") as log:
        module.run_gene_overlaps({"assembly": "GRCh38", "gene_overlap_upstream": 0, "gene_overlap_downstream": 0},
                                 log, "original.bed", reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for parameter in ("source", "reference", "intervals", "output"):
        parser.add_argument(parameter, type=Path)
    a = parser.parse_args()
    direct(a.source, a.reference, a.intervals, a.output)
