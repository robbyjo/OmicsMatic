# SPDX-License-Identifier: GPL-3.0-or-later
"""Construct a documented reference and a paired prefix for the P027 comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess


def need(value, why):
    if not value:
        raise ValueError(why)


def verify(src, prefix, manifest):
    pin, = [item for item in manifest if item["name"].startswith(prefix)]
    file = src / pin["name"]
    with file.open("rb") as f:
        algorithm = "sha256" if "sha256" in pin else "md5"
        need(file.stat().st_size == pin["bytes"] and
             hashlib.file_digest(f, algorithm).hexdigest() == pin[algorithm], "Check " + file.name)
    return file


def indices(source, dest, runtime, manifest):
    with gzip.open(verify(source, "Caenorhabditis_elegans.WBcel235.dna", manifest)) as inp, \
            (dest / "genome.fa").open("xb") as out:
        shutil.copyfileobj(inp, out)
    with gzip.open(verify(source, "Caenorhabditis_elegans.WBcel235.ncrna", manifest), "rt") as inp, \
            (dest / "structural.fa").open("x") as out:
        keep = False
        counts = {}
        for line in inp:
            if line.startswith(">"):
                kind = re.search(r"gene_biotype:(\S+)", line).group(1)
                keep = kind in {"rRNA", "tRNA", "snRNA", "snoRNA"}
                if keep:
                    counts[kind] = counts.get(kind, 0) + 1
            if keep:
                out.write(line)
        need(counts == {"rRNA": 22, "tRNA": 634, "snRNA": 129, "snoRNA": 346}, "Reference differs")
    print("Structural sequences", counts, flush=True)
    with gzip.open(verify(source, "Caenorhabditis_elegans.WBcel235.113.", manifest), "rt") as inp, \
            (dest / "annotation.gtf").open("x") as gtf, (dest / "genes.bed").open("x") as bed:
        for line in inp:
            gtf.write(line)
            if not line.startswith("#"):
                row = line.split("\t")
                if row[2] == "gene":
                    gene = re.search(r'gene_id "([^"]+)"', row[8]).group(1)
                    print(row[0], int(row[3]) - 1, row[4], gene, sep="\t", file=bed)
    (dest / "star").mkdir()
    (dest / "bt").mkdir()
    subprocess.run([runtime / "bin/bowtie2-build", "--threads", "2", "structural.fa", "bt/rna"],
                   cwd=dest, check=True)
    subprocess.run([runtime / "bin/STAR", "--runMode", "genomeGenerate", "--genomeDir", "star",
                    "--genomeFastaFiles", "genome.fa", "--sjdbGTFfile", "annotation.gtf",
                    "--sjdbOverhang", "149", "--genomeSAindexNbases", "12", "--runThreadN", "2"],
                   cwd=dest, check=True)


def pairs(source, dest, manifest, number):
    for mate in (1, 2):
        file = verify(source, f"SRR34482470_{mate}.", manifest)
        with gzip.open(file, "rb") as inp, (dest / f"R{mate}.fastq.gz").open("xb") as raw, \
                gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=4) as out:
            for _ in range(4 * number):
                line = inp.readline()
                need(line.endswith(b"\n"), "Short input")
                out.write(line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["indices", "pairs"])
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pairs", type=int, default=100000)
    args = parser.parse_args()
    try:
        files = json.loads(Path(__file__).with_name("sources.json").read_text())
        args.out.mkdir()
        if args.mode == "indices":
            indices(args.inputs, args.out, args.runtime.resolve(), files)
        else:
            need(args.pairs > 0, "Supply a positive pair count")
            pairs(args.inputs, args.out, files, args.pairs)
    except (PermissionError, FileNotFoundError) as exc:
        parser.exit(3, f"SKIP3. Install dependencies or supply the reference files. {exc}\n")
    except Exception as exc:
        parser.exit(2, f"FAIL2. Check reference versions, arguments and fresh output directory. {exc}\n")
