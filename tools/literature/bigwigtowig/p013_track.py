"""Verify the original normalized baseline mouse fibroblast track and its UCSC export."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

NAME = "GSE201852_MEF_merged_SeqDepthNorm.bw"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201852/suppl/" + NAME
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/bigwigtowig/P013-MEF-v1/"
SIZE = 246398556
SHA = "9e0ead1b9bfdf8c8a21cd059f74a116ec746557000244475716712860c5ee240"


def archive(path):
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if path.name != NAME or path.stat().st_size != SIZE or actual != SHA:
        raise ValueError("The study input differs from the original accession.")
    row = mirror_original(path, NAME, dict(source=URL, bytes=SIZE, sha256=SHA), PREFIX)
    return dict(paper="P013", geo_series="GSE201852", doi="10.1038/s41586-024-08333-9", objects=[row])


def census(path):
    sha = hashlib.sha256()
    chromosomes = {}
    size = sections = intervals = 0
    current = None
    with gzip.open(path, "rb") as stream:
        for line in stream:
            size += len(line)
            sha.update(line)
            if line.startswith(b"#bedGraph section "):
                header = line.split()[2]
                name, limits = header.rsplit(b":", 1)
                start, end = map(int, limits.split(b"-"))
                if start >= end or start < 0:
                    raise ValueError("Invalid section bounds")
                if name != current:
                    if name in chromosomes:
                        raise ValueError("Chromosome repeated out of order")
                    current = name
                    record = chromosomes[name] = dict(intervals=0, covered_bases=0, nonzero_bases=0, sections=0)
                    last_end = 0
                record["sections"] += 1
                sections += 1
                continue
            chrom, a, b, value = line.split()
            left, right = int(a), int(b)
            signal = float(value)
            if chrom != current or left < last_end or left < start or right > end or left >= right or not math.isfinite(signal):
                raise ValueError("Unexpected overlap, section, coordinate or signal")
            record["intervals"] += 1
            record["covered_bases"] += right - left
            if signal != 0:
                record["nonzero_bases"] += right - left
            last_end = right
            intervals += 1
    if intervals == 0:
        raise ValueError("Empty conversion")
    return dict(sha256=sha.hexdigest(), bytes=size, sections=sections, intervals=intervals,
                chromosomes={key.decode(): value for key, value in chromosomes.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["archive", "census"])
    parser.add_argument("input", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    result = archive(args.input) if args.mode == "archive" else census(args.input)
    args.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
