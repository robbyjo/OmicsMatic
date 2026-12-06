"""Restore a bounded chromosome 21 software control from the author's original publication."""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import urllib.request
from pathlib import Path


ROOT = "https://cdna.eva.mpg.de/neandertal/Vindija/"
BAM = ROOT + "bam/Pruefer_etal_2017/Vindija33.19/Vi33.19.chr21.indel_realn.bam"
VCF = ROOT + "VCF/Vindija33.19/chr21_mq25_mapab100.vcf.gz"
FASTA = "https://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.75.dna.chromosome.21.fa.gz"
REGION = "21:20000001-20100000"
CONTIG_MD5 = "2979a6085bfe28e3ad6f552f361ed74d"


def download(url, dest):
    with urllib.request.urlopen(url, timeout=120) as response, dest.open("xb") as handle:
        shutil.copyfileobj(response, handle)


def restore(refs, private):
    refs.mkdir(parents=True, exist_ok=True)
    private.mkdir(parents=True, exist_ok=False, mode=0o700)
    before = Path.cwd()
    try:
        os.chdir(private)
        archive = refs / FASTA.split("/")[-1]
        download(FASTA, archive)
        with gzip.open(archive, "rb") as inp, (private / "chr21.fa").open("xb") as out:
            shutil.copyfileobj(inp, out)
        with (private / "chr21.fa").open("rb") as inp:
            if inp.readline().split()[0] != b">21":
                raise ValueError("Expected the GRCh37 chromosome 21 sequence")
            md5 = hashlib.md5()
            for line in inp:
                md5.update(line.strip().upper())
            if md5.hexdigest() != CONTIG_MD5:
                raise ValueError("GRCh37 chromosome 21 digest mismatch")
        download(BAM + ".bai", private / "author.bai")
        download(VCF + ".tbi", private / "author.tbi")
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", "region.bam",
                        BAM + "##idx##" + str(private / "author.bai"), REGION], check=True)
        subprocess.run(["samtools", "index", "region.bam"], check=True)
        with (private / "published.vcf").open("xb") as out:
            subprocess.run(["tabix", "-h", VCF + "##idx##" + str(private / "author.tbi"), REGION], stdout=out, check=True)
        with (private / "published.vcf").open() as inp:
            published = sum(not line.startswith("#") for line in inp)
        reads = int(subprocess.check_output(["samtools", "view", "-c", "region.bam"]))
        if reads <= 0 or published <= 0:
            raise ValueError("Empty source interval")
        (private / "acquisition.json").write_text(json.dumps({"region": REGION, "reads": reads,
            "published_sites": published, "bam": BAM, "official_calls": VCF, "reference": FASTA,
            "reference_sequence_md5": CONTIG_MD5}, indent=2) + "\n")
    finally:
        os.chdir(before)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=lambda s: Path(s).resolve())
    parser.add_argument("private", type=lambda s: Path(s).resolve())
    restore(**vars(parser.parse_args()))
