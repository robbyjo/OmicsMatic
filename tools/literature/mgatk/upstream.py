#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise original mgatk 0.7.0 tenx kernels on a synthetic human-site control."""
import base64
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

URL = "https://files.pythonhosted.org/packages/8f/ad/de6a0dc7c3c8606f257a12491b0f0d22f84bb6b1ceff779df262b38d9fb8/mgatk-0.7.0.tar.gz"
ARCHIVE = "f42f5eb8fcfd38dd6ef3db853764071311cb70d841a73ff2f40f0a0c9e9d7de9"
KERNELS = {
    "sumstatsBPtenx": "eec93c9cb0d6618f5da7f55eccab809a2b5d1cad1578fcd9402222166c9a5fc4",
    "sumstatsBPtenx_overlap": "49a589c0a7583770dd3d3335dcfec956aec30ff39993fd12495ef63b21fac5d9",
}
SITES = [1227, 9369, 1230, 1233]


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def fixture():
    lines = ["@HD\tVN:1.6\tSO:queryname", "@SQ\tSN:chrM\tLN:16569"]

    def record(label, reverse, seq, start=1227, barcode="A", quality=None, mapping=40, cigar=None):
        fields = [label, 16 if reverse else 0, "chrM", start, mapping, cigar or f"{len(seq)}M",
                  "*", 0, 0, seq, quality or "I" * len(seq)]
        if barcode:
            fields.append("CB:Z:" + barcode)
        lines.append("\t".join(map(str, fields)))

    for index in range(36):
        for cell in ("A", "B"):
            record(f"a{index:03}", False, "A" if index % 3 == 0 else "G", barcode=cell)
            record(f"a{index:03}", True, "G" if index % 2 == 0 else "A", barcode=cell)
    # Overlap ties, reversed order, asymmetric qualities, indels and nonoverlap.
    record("b", True, "AAAAAAA")
    record("b", False, "GGGCGGC")
    record("c", False, "AGGCGGT", quality="JIIHIIJ")
    record("c", True, "GGGTGGC")
    record("d", False, "TCAGG", start=1226, cigar="1S2M1I1M")
    record("d", True, "C", start=9369)
    record("e", False, "GG", start=1226, cigar="1M1D1M")
    record("e", True, "T", start=9369)
    record("f", False, "C", mapping=10)
    record("f", True, "A", mapping=11, quality="6")
    record("g", False, "C", mapping=8)
    record("g", True, "T", mapping=10)
    record("h", False, "A", quality="5")
    record("h", True, "G", quality="4")
    record("i", False, "N")
    record("i", True, "T", mapping=0)
    record("j", True, "C")
    record("k", False, "G")
    record("k", False, "T")
    for strand in (False, False, True):
        record("l", strand, "A")
    record("m", True, "G", barcode=None)
    return ("\n".join(lines) + "\n").encode()


def run(directory):
    import numpy
    import pysam
    with urllib.request.urlopen(URL, timeout=45) as response:
        archive = response.read()
    if digest(archive) != ARCHIVE:
        raise ValueError("Unexpected mgatk archive. Verify provenance before running.")
    sam = directory / "input.sam"
    sam.write_bytes(fixture())
    bam = directory / "input.bam"
    with pysam.AlignmentFile(str(sam), "r") as reads:
        with pysam.AlignmentFile(str(bam), "wb", template=reads) as out:
            for read in reads:
                out.write(read)
    barcodes = directory / "barcodes"
    barcodes.write_bytes(b"A\nB\n")
    result = dict(pysam=pysam.__version__, numpy=numpy.__version__, archive=ARCHIVE, kernels=KERNELS,
                  input_sha256=digest(fixture()), bam_sha256=digest(bam.read_bytes()),
                  bam=base64.b64encode(bam.read_bytes()).decode(), cases={})
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        for kernel, expected in KERNELS.items():
            script = directory / (kernel + ".py")
            script.write_bytes(tar.extractfile("mgatk-0.7.0/mgatk/bin/python/" + script.name).read())
            if digest(script.read_bytes()) != expected:
                raise ValueError("Unexpected counting script")
            for threshold in (False, True):
                quality, mapping = (20, 10) if threshold else (0, 0)
                prefix = directory / "matrix"
                subprocess.run([sys.executable, "-B", script, bam, barcodes, prefix, "16569",
                                str(quality), "unused", str(mapping), "CB"], check=True, cwd=directory)
                counts = {f"{cell}:{site}": [0]*8 for cell in "AB" for site in SITES}
                for j, letter in enumerate("ACGT"):
                    for row in (directory / f"matrix.{letter}.txt").read_text().splitlines():
                        site, cell, forward, reverse = row.split(",")
                        if int(site) in SITES:
                            counts[f"{cell}:{site}"][j*2:j*2+2] = [int(forward), int(reverse)]
                result["cases"][kernel + ("_filtered" if threshold else "")] = counts
    return result


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="omics-mgatk-") as scratch:
        report = run(Path(scratch))
    print(json.dumps(report, sort_keys=True))
