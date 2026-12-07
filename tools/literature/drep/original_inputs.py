"""Prepare four verified freshwater reference FASTAs and their measured NCBI CheckM quality table."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references", type=Path, required=True, help="ORIGINAL-REFERENCES.json")
    p.add_argument("--originals", type=Path, required=True, help="Restored original files in the reference receipt")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    refs = json.loads(a.references.read_text())
    verified = {}
    for name, expected in refs["files"].items():
        original = (a.originals / name).read_bytes()
        assert len(original) == expected["bytes"] and hashlib.sha256(original).hexdigest() == expected["sha256"]
        verified[name] = original
    a.out.mkdir(mode=0o700)
    genomes = a.out / "genomes"
    genomes.mkdir()
    with (a.out / "genomes.list").open("x") as paths, (a.out / "quality.csv").open("x", newline="") as csvout:
        writer = csv.writer(csvout)
        writer.writerow(["genome", "completeness", "contamination"])
        for label in ("PCC7942", "PCC6301", "UTEX2973", "PCC6803"):
            taxon = refs["metadata"]["taxa"][label]
            accession = taxon["accession"]
            report = json.loads(verified[accession + "-record.json"])["reports"][0]
            assert report["accession"] == accession and report["organism"]["organism_name"] == taxon["species"]
            assert report["assembly_info"]["assembly_level"] == "Complete Genome"
            name = taxon["genomic_gzip_name"]
            published_md5 = next(line.split()[0] for line in verified[accession + "-md5checksums.txt"].decode().splitlines()
                                 if line.split()[1] == "./" + name)
            assert hashlib.md5(verified[name]).hexdigest() == published_md5
            sequence = gzip.decompress(verified[name])
            assert hashlib.sha256(sequence).hexdigest() == taxon["genomic_fasta_sha256"]
            target = genomes / (label + ".fna")
            target.write_bytes(sequence)
            paths.write(str(target.resolve()) + "\n")
            quality = report["checkm_info"]
            writer.writerow([target.name, quality["completeness"], quality["contamination"]])


if __name__ == "__main__":
    main()
