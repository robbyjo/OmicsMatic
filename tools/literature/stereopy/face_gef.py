"""Re-encode the verified C01939A4 bin-50 excerpt as a single-resolution GEF for the study comparison."""
import argparse
import gzip
import hashlib
from importlib.metadata import version
from pathlib import Path

import h5py
from gefpy.bgef_writer_cy import generate_bgef

DIGEST = "01cfab71d8ec6d6e9d94d28ac3e73de431256353885a15df8826c82a6d4fffe7"


def write_gef(source, output):
    if version("gefpy") != "1.1.20" or hashlib.sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Use GEFpy 1.1.20 and the pinned public bin-50 excerpt")
    output.mkdir(parents=True, exist_ok=False)
    with gzip.open(source, "rb") as stream:
        header = stream.readline()
        rows = sorted(stream, key=lambda row: row.partition(b"\t")[0])
    if header != b"geneID\tx\ty\tMIDCount\n" or len(rows) != 409755:
        raise ValueError("Unexpected excerpt schema or count")
    gem = output / "face-bin50.gem.gz"
    with gem.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:
        stream.write(b"#FileFormat=GEMv0.1\n#SortedBy=None\n#BinSize=1\n#STOmicsChip=C01939A4\n"
                     b"#OffsetX=0\n#OffsetY=0\n" + header)
        stream.writelines(rows)
    # Anchors are existing bin origins. Only the source resolution is available for comparison.
    dest = output / "face-bin50.gef"
    generate_bgef(str(gem), str(dest), n_thread=2, bin_sizes=[50])
    with h5py.File(dest) as gef:
        if set(gef["geneExp"]) != {"bin50"} or len(gef["geneExp/bin50/expression"]) != len(rows):
            raise ValueError("The GEF lost observations or contains unexpected resolutions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    write_gef(args.input, args.out)
