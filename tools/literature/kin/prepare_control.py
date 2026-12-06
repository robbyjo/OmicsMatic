"""Generate deterministic BAM, panel and contamination controls for the original KINgaroo."""
import argparse
import json
from pathlib import Path
import random
import pysam

SEED = 747321
SAMPLES = ["Ancient" + s for s in "ABCDEF"]
CHROMOSOMES = ["1", "2"]
INTERVAL = 1000000
WINDOWS = 25
SITES = 64


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    work = args.destination
    work.mkdir()
    bams = work / "bams"
    bams.mkdir()
    rng = random.Random(SEED)
    markers = []
    for chrom in CHROMOSOMES:
        for window in range(WINDOWS):
            for site in range(SITES):
                position = window * INTERVAL + 1000 + site * 100
                ref, alt = rng.sample("ACGT", 2)
                frequency = rng.uniform(0.12, 0.35)
                markers.append((chrom, position, ref, alt, frequency))
    with (work / "panel.bed").open("w") as out:
        for chrom, pos, ref, alt, _ in markers:
            print(chrom, pos, pos + 1, ref, alt, sep="\t", file=out)
    (work / "targets.txt").write_text("\n".join(SAMPLES) + "\n")
    (work / "contamination.tsv").write_text("name\tcontamination\n" + "".join(
        "%s\t%s\n" % (sample, i + 1) for i, sample in enumerate(SAMPLES)))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [
        {"SN": c, "LN": WINDOWS * INTERVAL} for c in CHROMOSOMES]}
    reads = {}
    for sample in SAMPLES:
        n = 0
        destination = bams / (sample + ".bam")
        with pysam.AlignmentFile(str(destination), "wb", header=header) as bam:
            for index, (chrom, pos, ref, alt, frequency) in enumerate(markers):
                alleles = [alt if rng.random() < frequency else ref for _ in range(2)]
                depth = rng.choices(range(6), weights=[1, 1, 2, 4, 4, 2])[0]
                for replicate in range(depth):
                    read = pysam.AlignedSegment()
                    read.query_name = "%s-%d-%d" % (sample, index, replicate)
                    read.query_sequence = "A" * 9 + rng.choice(alleles) + "A" * 10
                    read.query_qualities = pysam.qualitystring_to_array("I" * 20)
                    read.reference_id = CHROMOSOMES.index(chrom)
                    read.reference_start = pos - 9
                    read.mapping_quality = 60
                    read.cigartuples = [(0, 20)]
                    bam.write(read)
                    n += 1
        pysam.index(str(destination))
        reads[sample] = n
    print(json.dumps(dict(seed=SEED, reads=reads, panel_sites=len(markers), windows=WINDOWS * len(CHROMOSOMES)), indent=2))


if __name__ == "__main__":
    main()
