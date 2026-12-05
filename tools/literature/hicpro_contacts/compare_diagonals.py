"""Test symmetric cis matrix row sums against published counts at the four reported resolutions."""
import argparse
import csv
from io import StringIO
import json
import os
from pathlib import Path

from archive import SOURCES
from compare import CHROMS, counts, fingerprint, integer, private_copy, summarize, table_s3


def audit(work, private):
    for name in ("GSM9011325.pairs.gz", "mmc2.xlsx"):
        _, size, sha = SOURCES[name]
        if fingerprint(work / name) != dict(bytes=size, sha256=sha):
            raise ValueError("Unexpected original input: " + name)
    published, _ = table_s3(work / "mmc2.xlsx")
    independent = counts(work / "independent.tsv", False)
    bins = (10000, 25000, 40000, 1000000)
    observations = {(width, origin): {} for width in bins for origin in (0, 1)}
    with (work / "diagonals.tsv").open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != ["chrom", "bin_bp", "coordinate_origin", "diagonal_cis"]:
            raise ValueError("Expected complete independent diagonal counters")
        for row in reader:
            chrom = row["chrom"]
            table = observations[(integer(row["bin_bp"]), integer(row["coordinate_origin"]))]
            diagonal = integer(row["diagonal_cis"])
            if chrom not in CHROMS or chrom in table or diagonal > independent[chrom]["cis"]:
                raise ValueError("Unexpected or repeated autosome or invalid diagonal")
            table[chrom] = {"cis": 2 * independent[chrom]["cis"] - diagonal}
    summary = []
    details = StringIO()
    writer = csv.writer(details, delimiter="\t", lineterminator="\n")
    writer.writerow(["chrom", "bin_bp", "coordinate_origin", "symmetric_cis", "author_cis", "difference"])
    for (width, origin), table in observations.items():
        if set(table) != set(CHROMS):
            raise ValueError("Autosome missing from independent geometry")
        summary.append(dict(bin_bp=width, coordinate_origin=origin,
                            matrix_minus_author=summarize(table, published, CHROMS, "cis")))
        for chrom in CHROMS:
            val, author = table[chrom]["cis"], published[chrom]["cis"]
            writer.writerow([chrom, width, origin, val, author, val - author])
    if private.resolve() != private.absolute() or not private.is_dir() or private.stat().st_uid != os.getuid() or private.stat().st_mode & 0o077:
        raise ValueError("Use the owner-only private study results directory from compare.py")
    kept = {"diagonals.tsv": private_copy(private, "diagonals.tsv", (work / "diagonals.tsv").read_bytes()),
            "symmetric-cis.tsv": private_copy(private, "symmetric-cis.tsv", details.getvalue().encode("utf-8"))}
    return dict(definition="Each diagonal contact contributes one, each off-diagonal cis contact contributes two.",
                primary_origin="One-based deposited positions, floor((position - 1) / bin_bp).",
                sensitivity_origin="Zero-based alternative, floor(position / bin_bp).",
                autosomes=len(CHROMS), comparisons=summary, private_results=dict(directory=str(private), files=kept))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "private", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    result = audit(args.work, args.private)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
