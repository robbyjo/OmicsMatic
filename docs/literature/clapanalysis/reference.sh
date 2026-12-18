#!/usr/bin/env bash
# Direct P027 comparison on the paired prefix and Ensembl control references.
# Run from the directory containing runtime/, refs/, prefix/. Supply a NEW directory.
set -euo pipefail
export LC_ALL=C
top=$PWD
export PATH="$top/runtime/bin:$PATH"
mkdir -- "$1"
cd -- "$1"
ln -s "$top/prefix/R1.fastq.gz" R1.fastq.gz
ln -s "$top/prefix/R2.fastq.gz" R2.fastq.gz
trim_galore --paired --gzip --cores 1 --quality 20 --fastqc -o . R1.fastq.gz R2.fastq.gz
bowtie2 -p 1 -t -x "$top/refs/bt/rna" -1 R1_val_1.fq.gz -2 R2_val_2.fq.gz |
    samtools view -b -f 4 - | samtools sort -n -o unmapped.bam -
samtools fastq -1 forward.fq.gz -2 reverse.fq.gz -0 /dev/null -s /dev/null -n unmapped.bam
STAR --genomeDir "$top/refs/star" --readFilesIn forward.fq.gz reverse.fq.gz \
    --runThreadN 1 --readFilesCommand zcat --alignEndsType Local \
    --outFilterMatchNmin 100 --outFilterScoreMin 100 --outFilterIntronMotifs RemoveNoncanonical \
    --outFilterMultimapNmax 1 --outFilterType BySJout --outSAMunmapped Within --outReadsUnmapped Fastx
samtools view -b Aligned.out.sam | samtools sort -o sorted.bam -
java -Xmx4g -Djava.io.tmpdir="$PWD" -jar "$top/runtime/picard.jar" MarkDuplicates \
    I=sorted.bam O=unique.bam M=duplicates.txt REMOVE_DUPLICATES=true
samtools quickcheck unique.bam
samtools view -F 3332 unique.bam | awk 'BEGIN{FS=OFS="\t"} {$1=++i;print}' > primary.sam
samtools view -H unique.bam | cat - primary.sam | samtools view -b - |
    bedtools bamtobed -splitD -i stdin > blocks.bed
bedtools makewindows -b "$top/refs/genes.bed" -w 100 -i src > windows.bed
# A record that contributes two aligned blocks to one window still counts once.
bedtools intersect -a windows.bed -b blocks.bed -wa -wb |
    cut -f1-4,8 | sort -u -S 256M | cut -f1-4 | uniq -c > hits.txt
python3 - <<'PY'
from pathlib import Path
import gzip
import json
import subprocess
hits = {}
for row in Path("hits.txt").read_text().splitlines():
    count, key = row.strip().split(" ", 1)
    if key in hits:
        raise ValueError("duplicate window")
    hits[key] = int(count)
windows = total = 0
with open("windows.bed") as src, open("windows.tsv", "x") as dst:
    print("chrom", "start", "end", "gene", "reads", sep="\t", file=dst)
    for row in src:
        key = row.rstrip("\n")
        val = hits.pop(key, 0)
        print(key, val, sep="\t", file=dst)
        windows += 1
        total += val
if hits or total == 0:
    raise ValueError("unmatched windows or no hits")
def pairs(path):
    with gzip.open(path) as f:
        n = sum(1 for _ in f)
    if n % 4:
        raise ValueError("truncated records")
    return n // 4
def sam(*args):
    return int(subprocess.check_output(["samtools", "view", "-c", *args, "unique.bam"]))
data = dict(raw_pairs=pairs("R1.fastq.gz"), trimmed_pairs=pairs("R1_val_1.fq.gz"),
            unaligned_pairs=pairs("forward.fq.gz"), eligible_reads=sam("-F","3332"),
            bam_records=sam(), windows=windows, window_overlaps=total)
with open("expected.json", "x") as f:
    json.dump(data, f, indent=2)
print(data)
PY
