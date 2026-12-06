#!/usr/bin/env python3
"""Create deterministic nonbiological controls, or run one unmodified nf-core 1.2.1 release directly."""
import argparse
import bisect
import itertools
import gzip
import json
import os
from pathlib import Path
import random
import subprocess

DNA = "ACGT"
COMPLEMENT = str.maketrans(DNA, "TGCA")


def geometric_templates(seed, genome, group_index, peak_pattern):
    # Build a finite geometric copy-count spectrum and unique alignable fragment endpoints.
    # This is an explicit positive control for preseq's seed-1 rational extrapolation.
    templates = []
    used = set()
    target_depth = 54000 if peak_pattern == "overdispersed" else 18000
    cumulative = []
    if peak_pattern == "overdispersed":
        # Give each locus a shared baseline and independent replicate effects. Abundance
        # heterogeneity follows a gamma model with larger relative variance at lower means.
        baseline = random.Random(52213)
        weights = []
        for cluster in range(550):
            mean = 30 * (0.2 + baseline.gammavariate(1.8, 0.6))
            if cluster % 5 in (0, 1):
                mean *= 2.5 if cluster % 2 == group_index else 0.45
            dispersion = 0.12 + 3 / mean
            weights.append(mean * seed.gammavariate(1 / dispersion, dispersion))
        cumulative = list(itertools.accumulate(weights))
    for copies in range(1, 120):
        families = round(target_depth * 0.25 * 0.5 ** (copies - 1))
        for _ in range(families):
            while True:
                reverse = seed.random() < 0.5
                size = seed.randrange(115, 252)
                chrom = "chrM" if seed.random() < 0.012 else "chr1"
                if group_index < 2 and chrom == "chr1" and peak_pattern == "overdispersed" and seed.random() < 0.82:
                    cluster = bisect.bisect_left(cumulative, seed.random() * cumulative[-1])
                    start = round(seed.gauss(1600+5500*cluster, 32+cluster % 15) - size/2)
                elif group_index < 2 and chrom == "chr1" and peak_pattern == "strand-model" and seed.random() < 0.82:
                    cluster = seed.randrange(175) if seed.random() < 0.77 else seed.randrange(175+45*group_index, 220+45*group_index)
                    start = round(seed.gauss(1600+5500*cluster, 25+cluster % 9) - size/2)
                elif group_index < 2 and chrom == "chr1" and peak_pattern == "distributed" and seed.random() < 0.68:
                    cluster = seed.randrange(30) if seed.random() < 0.6 else seed.randrange(30+15*group_index, 45+15*group_index)
                    start = round(seed.gauss(1500+6500*cluster, 190+6*(cluster % 7)))
                else:
                    start = seed.randrange(len(genome[chrom])-size)
                start = max(0, min(start, len(genome[chrom])-size))
                ends = {(chrom, start), (chrom, start+size-50), (chrom, start+size-1)}
                if used.isdisjoint(ends):
                    used.update(ends)
                    break
            templates.extend([(chrom, start, size, reverse)] * copies)
    seed.shuffle(templates)
    return templates


def prepare_fixture(root, duplicate_profile, modes, peak_pattern, calibration):
    root.mkdir()
    rng = random.Random(20261206)
    genome_size = {"overdispersed": 3500000, "strand-model": 1500000, "distributed": 400000}[peak_pattern]
    (root / "control-spec.json").write_text(json.dumps({"macs_genome_size": genome_size, "peak_pattern": peak_pattern}))
    genome = {name: "".join(rng.choices(DNA, k=length)) for name, length in [("chr1", genome_size), ("chrM", 12000)]}
    with (root / "genome.fa").open("w") as fasta:
        for chrom, seq in genome.items():
            fasta.write(">" + chrom + "\n")
            for i in range(0, len(seq), 72):
                fasta.write(seq[i:i + 72] + "\n")
    with (root / "genes.gtf").open("w") as gtf:
        for i in range(genome_size // 6500 - 1):
            start = 1250 + 6500 * i
            attrs = f'gene_id "G{i:03}"; transcript_id "T{i:03}"; gene_name "G{i:03}"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
            for feature, end in [("gene", start+2400), ("transcript", start+2400), ("exon", start+900)]:
                gtf.write(f"chr1\tsynthetic\t{feature}\t{start}\t{end}\t.\t{'+' if i % 2 == 0 else '-'}\t.\t{attrs}\n")
    chip = ["group,replicate,fastq_1,fastq_2,antibody,control"]
    atac = ["group,replicate,fastq_1,fastq_2"]
    for index, group in enumerate(["A", "B", "INPUT"]):
        for replicate in [1, 2]:
            seed = random.Random(41100 + index * 100 + replicate)
            sample = group + str(replicate)
            files = [root / f"{sample}_{mate}.fastq.gz" for mate in (1, 2)]
            with files[0].open("wb") as a, files[1].open("wb") as b:
                with gzip.GzipFile(filename="", fileobj=a, mode="wb", mtime=0) as left, gzip.GzipFile(filename="", fileobj=b, mode="wb", mtime=0) as right:
                    templates = []
                    predetermined = geometric_templates(seed, genome, index, peak_pattern) if duplicate_profile == "geometric" else None
                    if calibration and predetermined is not None:
                        with (root / (sample+".unique-first-mates.bed")).open("w") as bed:
                            for number, (ch, left_start, width, rev) in enumerate(sorted(set(predetermined))):
                                pos = left_start + width - 50 if rev else left_start
                                bed.write(f"{ch}\t{pos}\t{pos+50}\tfragment{number}\t0\t{'-' if rev else '+'}\n")
                    for j in range(len(predetermined) if predetermined is not None else 18000):
                        strand = seed.random() < 0.5
                        span = seed.randrange(115, 252)
                        chrom = "chrM" if seed.random() < 0.012 else "chr1"
                        seq = genome[chrom]
                        if index < 2 and chrom == "chr1" and seed.random() < 0.68:
                            if seed.random() < 0.6:
                                cluster = seed.randrange(0, 30)
                            else:
                                cluster = seed.randrange(30 + 15 * index, 45 + 15 * index)
                            start = round(seed.gauss(1500 + 6500 * cluster, 190 + 6 * (cluster % 7)))
                        else:
                            start = seed.randrange(0, len(seq)-span)
                        if duplicate_profile == "amplified" and j >= 10000:
                            # A skewed, reproducible amplification distribution supplies copy counts 1,2,3,4+ for preseq.
                            chrom, start, span, strand = templates[int(seed.random() ** 2 * len(templates))]
                            seq = genome[chrom]
                        elif predetermined is not None:
                            chrom, start, span, strand = predetermined[j]
                            seq = genome[chrom]
                        elif j < 3000:
                            templates.append((chrom, start, span, strand))
                        start = max(0, min(start, len(seq)-span))
                        first, second = seq[start:start+50], seq[start+span-50:start+span].translate(COMPLEMENT)[::-1]
                        if strand:
                            first, second = second, first
                        for mate, read, out in [(1, first, left), (2, second, right)]:
                            out.write(f"@{sample}:{j}/{mate}\n{read}\n+\n{'I'*50}\n".encode())
            base = ",".join([group, str(replicate), *(str(p.resolve()) for p in files)])
            chip_base = base if modes == "paired-narrow" else ",".join([group, str(replicate), str(files[0].resolve()), ""])
            chip.append(chip_base + (",MARK,INPUT" if group != "INPUT" else ",,"))
            if group != "INPUT":
                atac.append(base)
    for name, rows in [("chipseq", chip), ("atacseq", atac)]:
        (root / (name + ".csv")).write_text("\n".join(rows) + "\n")
    # The short artificial contigs do not represent a real organism's ENCODE TSS/ataqv database.
    params = {"fingerprint_bins": 50}
    if modes == "paired-narrow":
        params["narrow_peak"] = True
    (root / "chipseq-parameters.json").write_text(json.dumps({**params, "single_end": modes == "study"}))
    (root / "atacseq-parameters.json").write_text(json.dumps({**params, "mito_name": "chrM"}))


def run_direct(args):
    out = args.out.resolve()
    out.mkdir()
    source, engine, image, fixture = (p.resolve() for p in [args.source, args.engine, args.prefix, args.fixture])
    external = out / "configs"
    external.mkdir()
    (external / "nfcore_custom.config").write_text("// Local empty institutional configuration for this control.\n")
    config = out / "host.config"
    config.write_text("process.executor = 'local'\nexecutor.cpus = 12\nexecutor.memory = '34359738368 B'\n"
                      + f"process.shell = ['{image}/bin/exec', '/bin/bash', '-euo', 'pipefail']\n")
    params = json.loads((fixture / (args.pipeline + "-parameters.json")).read_bytes())
    params.update(input=str(fixture / (args.pipeline + ".csv")), fasta=str(fixture / "genome.fa"), gtf=str(fixture / "genes.gtf"),
                  custom_config_base=str(external), outdir=str(out/"results"), tracedir=str(out/"results/pipeline_info"),
                  macs_gsize=json.loads((fixture/"control-spec.json").read_text())["macs_genome_size"] if (fixture/"control-spec.json").is_file() else 400000, max_memory="8.GB", max_cpus=2, max_time="3.h")
    (out / "params.json").write_text(json.dumps(params, indent=2))
    (out / "home").mkdir()
    env = dict(PATH="/usr/bin:/bin", LANG="C.UTF-8", LC_ALL="C.UTF-8", TZ="UTC", HOME=str(out/"home"), NXF_HOME=str(out/"nxf-home"),
               CAPSULE_CACHE_DIR=str(engine/"capsule"), NXF_JAVA_HOME=str(engine/"java"), NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true",
               NXF_ANSI_LOG="false", NXF_PLUGINS_DEFAULT="false", NXF_ENABLE_SECRETS="false",
               NXF_OPTS="-Xms32m -Xmx1024m -XX:ReservedCodeCacheSize=128m -XX:ActiveProcessorCount=8")
    command = ["/usr/bin/bash", str(engine/"nextflow"), "-C", str(source/"nextflow.config")+","+str(config),
               "-log", str(out/"nextflow.log"), "run", str(source/"main.nf"), "-ansi-log", "false", "-params-file",
               str(out/"params.json"), "-work-dir", str(out/"work"), "-with-trace", str(out/"trace.tsv")]
    with (out/"console.log").open("w") as log:
        rc = subprocess.run(command, env=env, cwd=out, stdout=log, stderr=subprocess.STDOUT).returncode
    (out/"exit-code.txt").write_text(str(rc)+"\n")
    raise SystemExit(rc)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    f = sub.add_parser("fixture")
    f.add_argument("--out", type=Path, required=True)
    f.add_argument("--duplicate-profile", choices=["geometric", "amplified", "low"], default="geometric")
    f.add_argument("--modes", choices=["study", "paired-narrow"], default="study")
    f.add_argument("--peak-pattern", choices=["distributed", "strand-model", "overdispersed"], default="distributed")
    f.add_argument("--calibration-bed", action="store_true", help="Emit the known single-end molecule positions before alignment.")
    d = sub.add_parser("direct")
    d.add_argument("--pipeline", choices=["atacseq", "chipseq"], required=True)
    for name in ["source", "prefix", "engine", "fixture", "out"]:
        d.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    if args.command == "fixture":
        prepare_fixture(args.out.resolve(), args.duplicate_profile, args.modes, args.peak_pattern, args.calibration_bed)
    else:
        run_direct(args)


if __name__ == "__main__":
    main()
