"""Extract an explicitly bounded, deterministic control from the original 10x human PBMC fragments."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main(refs, output):
    output.mkdir(parents=True, exist_ok=False)
    fragments = refs / "atac_pbmc_500.tsv.gz"
    annotation = refs / "gencode_v41_GRCh38.gff3.gz"
    if digest(fragments) != "196c5d7ee0169957417e9f4d5502abf1667ef99453328f8d290d4a7f3b205c6c":
        raise ValueError("Restore the PBMC 500 archive identified in SnapATAC2 2.4.0 datasets.py.")
    if digest(annotation) != "b82a655bdb736ca0e463a8f5d00242bedf10fa88ce9d651a017f135c7c4e9285":
        raise ValueError("Restore the original SnapATAC2 GRCh38 GENCODE v41 basic GFF3.")
    chrom = "chr1"
    stop = 30_000_000
    counts = Counter()

    def each_fragment():
        with gzip.open(fragments, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if fields[0] == chrom and int(fields[2]) <= stop:
                    yield fields

    for fields in each_fragment():
        counts[fields[3]] += 1
    ordered = sorted(counts, key=lambda k: (-counts[k], k))[:180]
    selected = set(ordered)
    with (output / "fragments.tsv").open("w") as handle:
        for fields in each_fragment():
            if fields[3] in selected:
                handle.write("\t".join(fields[:5]) + "\n")
    with gzip.open(annotation, "rt") as src, (output / "genes.gff3").open("w") as dest:
        for line in src:
            if line.startswith("#"):
                if line.startswith("##gff-version"):
                    dest.write(line)
                continue
            fields = line.split("\t")
            if fields[0] == chrom and int(fields[3]) <= stop + 2000:
                dest.write(line)
    sizes = (refs / "hg38.chrom.sizes").read_text().splitlines()
    size = next(line for line in sizes if line.split("\t")[0] == chrom)
    (output / "chrom.sizes").write_text(size + "\n")
    with gzip.open(refs / "hg38-blacklist.v2.bed.gz", "rt") as src, (output / "blacklist.bed").open("w") as dest:
        for line in src:
            if line.startswith(chrom + "\t"):
                dest.write(line)
    (output / "selection.json").write_text(json.dumps(dict(source="10x human PBMC 500", chromosome=chrom,
        upper_endpoint=stop, cell_count=len(selected), selected_fragment_rows=sum(counts[k] for k in ordered),
        selection="180 barcodes with most observed distinct fragments entirely within chr1:0-30Mb; lexical tiebreak. Original coordinates retained."), indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("references", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    main(a.references, a.out)
