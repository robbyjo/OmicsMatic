# SPDX-License-Identifier: GPL-3.0-or-later
"""Build a sites-only VCF transport control from the start of GCST90474458."""
import argparse
import gzip
import hashlib
import io
import re
from pathlib import Path

PREFIX = "8c6c2826dd17ccd86fcc2b81fd0e83c4a80faa366af7a3eda30d898079984afc"


def project(source):
    with source.open("rb") as stream:
        prefix = stream.read(8 * 1024 * 1024)
    if hashlib.sha256(prefix).hexdigest() != PREFIX:
        raise ValueError("Expected the first 8 MiB of the original GCST90474458.tsv.gz")
    result = io.StringIO()
    result.write("##fileformat=VCFv4.2\n##contig=<ID=10>\n")
    result.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    previous = 0
    with gzip.open(io.BytesIO(prefix), "rt", encoding="ascii") as stream:
        fields = next(stream).rstrip("\r\n").split("\t")
        if fields[:4] != ["chromosome", "base_pair_location", "effect_allele", "other_allele"] or fields[8] != "ID":
            raise ValueError("Unexpected summary table header")
        for row in range(2, 50002):
            record = next(stream).rstrip("\r\n").split("\t")
            chrom, pos, alt, ref = record[:4]
            # Use the literal ordering in the site ID as a format control.
            # This does not establish reference concordance or allele orientation elsewhere.
            if (chrom != "10" or int(pos) < previous or int(pos) <= 0
                    or not all(re.fullmatch("[ACGT]+", allele) for allele in (ref, alt))
                    or record[8].split(":") != [chrom, pos, ref, alt]):
                raise ValueError(f"Unexpected site at line {row}")
            previous = int(pos)
            result.write(f"{chrom}\t{pos}\t{record[8]}\t{ref}\t{alt}\t.\t.\t.\n")
    return result.getvalue().encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = project(args.source)
    with args.out.open("xb") as stream:
        stream.write(data)
    print(len(data), hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
