"""Recover the SG-NEx observational chr22 control and the exact producer reference."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import subprocess
import urllib.request

import pysam

BASE = "https://sg-nex-data.s3.ap-southeast-1.amazonaws.com/data/"
FA = BASE + "annotations/genome_fasta/hg38_sequins_SIRV_ERCCs_longSIRVs.fa"
GTF = BASE + "annotations/gtf_file/hg38_sequins_SIRV_ERCCs_longSIRVs_v5_reformatted.gtf"
ENSEMBL = "https://ftp.ensembl.org/pub/release-91/gtf/homo_sapiens/Homo_sapiens.GRCh38.91.gtf.gz"
SAMPLE = "SGNex_MCF7_directRNA_replicate3_run1"
BAM = BASE + "sequencing_data_ont/bam/genome/" + SAMPLE + "/" + SAMPLE + ".bam"
START, END = 37000000, 44000000


def reference(root):
    with urllib.request.urlopen(FA + ".fai") as stream:
        entry = next(row for row in stream if row.startswith(b"22\t")).split()
    length, offset, bases, width = map(int, entry[1:5])
    size = length + (length - 1) // bases * (width - bases)
    request = urllib.request.Request(FA, headers={"Range": f"bytes={offset}-{offset + size - 1}"})
    with urllib.request.urlopen(request) as response:
        assert response.status == 206
        sequence = b"".join(response.read().splitlines())
    assert len(sequence) == length == 50818468
    path = root / "chr22.fa"
    with path.open("wb") as outf:
        outf.write(b">22\n")
        for i in range(0, len(sequence), 80):
            outf.write(sequence[i:i+80] + b"\n")
    pysam.faidx(str(path))


def annotation(root):
    path = root / "producer-chr22.gtf"
    with urllib.request.urlopen(GTF) as response, path.open("wb") as outf:
        for row in response:
            if row.startswith(b"22\t"):
                outf.write(row)
    assert path.stat().st_size > 10000
    with urllib.request.urlopen(ENSEMBL) as source, gzip.GzipFile(fileobj=source) as rows, (root / "chr22.gtf").open("wb") as dest:
        for row in rows:
            if row.startswith(b"22\t"):
                dest.write(row)


def measured(root):
    index = root / "remote.bai"
    urllib.request.urlretrieve(BAM + ".bai", index)
    path = root / "mcf7.bam"
    with pysam.AlignmentFile(BAM, "rb", index_filename=str(index)) as upstream:
        dictionary = upstream.header.to_dict()
        dictionary["SQ"] = [x for x in dictionary["SQ"] if x["SN"] == "22"]
        header = pysam.AlignmentHeader.from_dict(dictionary)
        with pysam.AlignmentFile(path, "wb", header=header) as subset:
            for row in upstream.fetch("22", START, END):
                if row.reference_start < START or row.reference_end > END:
                    continue
                assert row.next_reference_id == -1
                subset.write(pysam.AlignedSegment.fromstring(row.to_string(), header))
    pysam.index(str(path))
    with (root / "observed.fastq").open("wb") as reads:
        subprocess.run(["samtools", "fastq", "-F", "0x904", str(path)], stdout=reads, check=True)
    assert (root / "observed.fastq").stat().st_size > 5000


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    root = parser.parse_args().out
    root.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(f, root) for f in (reference, annotation, measured)]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
