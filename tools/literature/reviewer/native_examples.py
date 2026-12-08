"""Run the published v0.2.7 examples without modifying the upstream checkout."""
import argparse
from pathlib import Path
import subprocess

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("executable", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    tests = args.source / "reviewer/tests"
    inputs = tests / "inputs"
    bams = sorted((inputs / "bamlets").glob("*.bam"))
    if len(bams) != 13:
        raise ValueError("Expected the 13 BAMlets shipped in v0.2.7")
    args.out.mkdir()
    for bam in bams:
        locus, sample = bam.stem.split("_")
        prefix = args.out / bam.stem
        with prefix.with_suffix(".log").open("w") as log:
            subprocess.run([str(args.executable), "--reads", str(bam), "--vcf",
                str(inputs / "vcfs" / (sample + ".vcf")), "--reference",
                str(inputs / "genomes/HG38_chr16.fa"), "--catalog",
                str(inputs / "catalogs/stranger_variant_catalog_hg38_chr16.json"),
                "--locus", locus, "--output-prefix", str(prefix)], stdout=log, stderr=log, check=True)
    print(f"Processed {len(bams)} source cases")

if __name__ == "__main__":
    main()
