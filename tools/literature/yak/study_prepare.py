"""Restore the bounded public 1000 Genomes/HGSVC inputs into a new private analysis directory.

Requires curl, samtools, minimap2 and the GCS-restored public references. The six
full assembly FASTAs are needed to recalculate the publisher's assembly N50s.
Download size is approximately 5.5 GB, plus the bounded alignment intervals.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import shutil
import subprocess

from study_haplotypes import CASES

RUNS = {"HG00512": "ERR3988780", "HG00513": "ERR3241684", "HG03124": "ERR3242495",
        "HG03123": "ERR3242496", "NA12891": "ERR3989341", "NA12892": "ERR3989342"}
ASSEMBLIES = (("040450895", "040450915"), ("040449955", "040449975"), ("040449535", "040449575"))
SHORT_REGION = "chr11:1000001-1400000"
HIFI_REGION = "chr11:1058818-1471308"
LONG_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/20250307_Alignments_HiFi_T2T/HG00514_20250307_Alignments_HiFi_T2T.bam"


def run(args, out=None, cwd=None):
    subprocess.run(list(map(str, args)), stdout=out, cwd=cwd, check=True)


def restore_assembly(case, authors, region, input_dir, mapper):
    prefix, digits = case
    accession = "GCA_" + digits + ".1"
    folder = accession + "_ASM" + str(int(digits) // 10) + "v1"
    url = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/" + "/".join(digits[i:i + 3] for i in (0, 3, 6)) + "/" + folder + "/" + folder + "_genomic.fna.gz"
    genome = authors / (prefix + ".fna.gz")
    run(["curl", "-fL", "--retry", 3, "-o", genome, url])
    with (input_dir / (prefix + ".paf")).open("xb") as f:
        run([mapper, "-t4", "-cx", "asm10", genome, region], f)


def read_region(sample, run_id, reference, folder):
    supplementary = "additional_698_related/" if run_id.startswith("ERR398") else ""
    url = ("https://s3.amazonaws.com/1000genomes/1000G_2504_high_coverage/" + supplementary +
           "data/" + run_id + "/" + sample + ".final.cram")
    bam = folder / (sample + ".bam")
    run(["samtools", "view", "-b", "--no-PG", "-F", 2304, "-T", reference, "-o", bam, url, SHORT_REGION], cwd=folder)
    run(["samtools", "quickcheck", bam])
    fastx(bam, folder / (sample + ".fa.gz"), "fasta")


def fastx(bam, out, mode):
    with gzip.open(str(out), "wb") as dest, subprocess.Popen(["samtools", mode, "-n", str(bam)], stdout=subprocess.PIPE) as child:
        shutil.copyfileobj(child.stdout, dest)
        if child.wait():
            raise RuntimeError("samtools " + mode + " failed")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--sources", type=Path, required=True)
    p.add_argument("--minimap2", type=Path, required=True)
    a = p.parse_args()
    study, src = a.study.resolve(), a.sources.resolve()
    study.mkdir(parents=True, exist_ok=False)
    folder = study / "P235-input"
    folder.mkdir()
    authors = study / "P235-authors"
    authors.mkdir()
    reference = folder / "chr11.fa"
    with gzip.open(str(src / "GRCh38-chr11.fa.gz"), "rb") as compressed, reference.open("xb") as f:
        shutil.copyfileobj(compressed, f)
    run(["samtools", "faidx", reference])
    region = folder / "region.fa"
    with region.open("xb") as o:
        run(["samtools", "faidx", reference, SHORT_REGION], o)
    for name, run_id in RUNS.items():
        read_region(name, run_id, reference, folder)
    hifi = folder / "HG00514-HiFi.bam"
    run(["samtools", "view", "-b", "--no-PG", "-F", 2308, "-o", hifi, LONG_URL, HIFI_REGION], cwd=folder)
    run(["samtools", "quickcheck", hifi])
    fastx(hifi, folder / "HG00514-HiFi.fq.gz", "fastq")
    inputs = [(ca[0] + "-hap" + str(i), number) for ca, pair in zip(CASES, ASSEMBLIES) for i, number in enumerate(pair, 1)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(lambda part: restore_assembly(part, authors, region, folder, a.minimap2), inputs))
