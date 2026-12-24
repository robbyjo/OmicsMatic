#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract only the RNA rows from the deposited KP4 multiome matrix (GSM9343186)."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

FILES = {
    "GSM9343186_matrix.mtx.gz": "19cd3f4f2f4496cc582d1bcb1a477864e772af68129b8d00ac4dad717651ebcd",
    "GSM9343186_features.tsv.gz": "21204117b5d6ea844b274db03bac7ddb9f07c8a0360108292099dfebea2b0e71",
    "GSM9343186_barcodes.tsv.gz": "61d70b13cf0151b821088735d733cf6899fb61953851b4e485d980c2d694a9c1",
}


def require(value, message):
    if not value:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    require(not args.out.exists() and args.out.parent.is_dir(), "Choose a new output directory")
    for name, expected in FILES.items():
        h = hashlib.sha256()
        with (args.source / name).open("rb") as f:
            for block in iter(lambda: f.read(1024 * 1024), b""):
                h.update(block)
        require(h.hexdigest() == expected, f"Check SHA-256 for {name}")
    with gzip.open(args.source / "GSM9343186_features.tsv.gz", "rt", encoding="utf-8") as f:
        features = [line.rstrip("\r\n").split("\t") for line in f]
    with gzip.open(args.source / "GSM9343186_barcodes.tsv.gz", "rt", encoding="utf-8") as f:
        cells = f.read().splitlines()
    n = 36601
    require(len(features) == 148471 and len(cells) == len(set(cells)) == 9511, "Unexpected dimensions")
    require(all(row[2] == ("Gene Expression" if i < n else "Peaks")
                for i, row in enumerate(features)), "Unexpected modality order")
    with tempfile.TemporaryDirectory(dir=args.out.parent) as t:
        stage = Path(t) / "rna"
        stage.mkdir()
        (stage / "features.tsv").write_text("".join("\t".join(r[:2]) + "\n" for r in features[:n]),
                                           encoding="utf-8")
        (stage / "cells.tsv").write_text("\n".join(cells) + "\n", encoding="utf-8")
        total = kept = 0
        with gzip.open(args.source / "GSM9343186_matrix.mtx.gz", "rb") as f, \
                tempfile.TemporaryFile(dir=t) as body:
            header = f.readline()
            require(header.strip() == b"%%MatrixMarket matrix coordinate integer general", "Bad header")
            line = f.readline()
            while line.startswith(b"%"):
                line = f.readline()
            require(line.split() == [b"148471", b"9511", b"110129562"], "Unexpected matrix dimensions")
            for line in f:
                total += 1
                if int(line.partition(b" ")[0]) <= n:
                    body.write(line)
                    kept += 1
            require(total == 110129562 and kept > 0, "Incomplete source")
            body.seek(0)
            with (stage / "rna.mtx").open("xb") as matrix:
                matrix.write(header)
                matrix.write(f"{n} {len(cells)} {kept}\n".encode("ascii"))
                shutil.copyfileobj(body, matrix, 1024 * 1024)
        report = dict(genes=n, cells=len(cells), rna_entries=kept, peak_entries=total - kept, sha256=FILES)
        (stage / "source.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        stage.rename(args.out)
        print(json.dumps(report))


if __name__ == "__main__":
    main()
