#!/usr/bin/env python3
"""Build the published Bhérer GRCh37 sex-specific autosomal map and verify Campbell interference parameters."""
import argparse
import hashlib
import io
import os
import tarfile
import tempfile
import urllib.request
from pathlib import Path

SOURCE = "https://raw.githubusercontent.com/cbherer/Bherer_etal_SexualDimorphismRecombination/0456f74ab8a2dce4d5172914bb799ff3d26d0b43/Refined_genetic_map_b37.tar.gz"
PARAM = "https://raw.githubusercontent.com/williamslab/ped-sim/86937a333b901211bd705219fca6f4df5ae751fa/interfere/nu_p_campbell.tsv"
DIGESTS = {"Refined_genetic_map_b37.tar.gz": "673e5efd83b18428ce97251d33c3a310e4711c471b3231d1eccf210075703943",
           "refined_mf.simmap": "e5cf4af7f914f9d675c3e3c5d7648775aefd456710dcab826195148ee7aadae1",
           "nu_p_campbell.tsv": "825648443c400c89103295dc0a29804c969164c54e2570a3084403bb778ca1a1"}


def keep(directory, name, data):
    if hashlib.sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Reference checksum mismatch: {name}")
    path = directory / name
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"Different local reference exists: {name}")
        return
    with tempfile.NamedTemporaryFile(dir=directory) as temp:
        temp.write(data)
        temp.flush()
        os.link(temp.name, path)


def build(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name, url in (("Refined_genetic_map_b37.tar.gz", SOURCE), ("nu_p_campbell.tsv", PARAM)):
        path = directory / name
        if path.exists():
            data = path.read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=120) as source:
                data = source.read()
        keep(directory, name, data)
    contents = {}
    names = {f"Refined_genetic_map_b37/{sex}_chr{chrom}.txt" for sex in ("male","female") for chrom in range(1,23)}
    with tarfile.open(directory / "Refined_genetic_map_b37.tar.gz", "r|gz") as source:
        for item in source:
            if item.isfile() and item.name in names:
                contents[item.name] = source.extractfile(item).read()
    if set(contents) != names:
        raise ValueError("Incomplete set of 22 autosomal maps for both sexes")
    output = io.BytesIO()
    output.write(b"#chr\tpos\tmale_cM\tfemale_cM\n")
    for chrom in range(1,23):
        male, female = (io.BytesIO(contents[f"Refined_genetic_map_b37/{sex}_chr{chrom}.txt"])
                        for sex in ("male","female"))
        next(male)
        next(female)
        for left, right in zip(male, female, strict=True):
            m, f = left.split(), right.split()
            if m[1] == f[1]:
                if m[0] != f[0] or m[0] != f"chr{chrom}".encode():
                    raise ValueError("Mismatched map chromosome")
                output.write(b"\t".join([m[0][3:],m[1],m[3],f[3]]) + b"\n")
    keep(directory, "refined_mf.simmap", output.getvalue())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    build(p.parse_args().directory)
