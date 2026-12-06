"""Summarize only gene IDs and implied TSS coordinates from the public P157 cis-eQTL table."""
import argparse
import csv
from collections import Counter, defaultdict
import io
import json
from pathlib import Path
from zipfile import ZipFile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    tally = defaultdict(Counter)
    with ZipFile(args.archive) as archive:
        member, = [n for n in archive.namelist() if n.endswith("/eqtl_releasedata_v0.1.tsv")]
        with archive.open(member) as binary:
            reader = csv.reader(io.TextIOWrapper(binary, encoding="utf-8"), delimiter="\t")
            fields = next(reader)
            variant, gene, offset = map(fields.index, ("variant_id_hg38", "gene_id", "tss_distance"))
            for row in reader:
                chromosome, pos, _, _ = row[variant].split(":")
                key = chromosome + ":" + str(int(pos) - int(row[offset]))
                tally[row[gene]][key] += 1
    with args.out.open("x") as out:
        json.dump({"member": member, "rows": sum(sum(r.values()) for r in tally.values()), "coordinates": tally}, out)


if __name__ == "__main__":
    main()
