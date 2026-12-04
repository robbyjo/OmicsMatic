"""Restore the public inputs for the BCFtools study benchmarks using BCFtools 1.19."""
import argparse
import json
from pathlib import Path
import subprocess
import textwrap
import urllib.request

PHASE3 = ("https://1000genomes.s3.amazonaws.com/release/20130502/"
          "ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz")
UCSC = "https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr22;start=20000000;end=21500000"
SUPPLEMENTS = {
    "P159-supplement.pdf": "https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01910-8/MediaObjects/41588_2024_1910_MOESM1_ESM.pdf",
    "P214-tables.xlsx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13277683.1/mmc2.xlsx"
}
REGION = "22:20000001-21500000"
SAMPLES = "HG00096,HG00097,HG00099,HG00100"


def prepare(root):
    root.mkdir()
    target=root/"phase3.chr22.vcf.gz"
    subprocess.run(["bcftools","view","--no-version","-r",REGION,"-s",SAMPLES,"-I","-Oz","-o",str(target),PHASE3],check=True)
    subprocess.run(["bcftools","index",str(target)],check=True)
    with urllib.request.urlopen(UCSC,timeout=60) as stream:
        dna=json.load(stream)["dna"].upper()
    if len(dna)!=1500000:
        raise ValueError("Incomplete GRCh37 reference sequence")
    (root/"chr22-region.fa").write_bytes((">"+REGION+"\n"+"\n".join(textwrap.wrap(dna,80))+"\n").encode())
    for name,url in SUPPLEMENTS.items():
        with urllib.request.urlopen(url,timeout=60) as stream:
            (root/name).write_bytes(stream.read())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("directory",type=Path)
    prepare(p.parse_args().directory)
