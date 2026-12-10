"""Align all verified contiguous RPE1 FASTQ chunks as one library and coordinate-sort the stream."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def align(stage, binary, prefix, samtools, threads, sort_threads):
    if (stage / "trim-ready").read_text().strip() != "PASS":
        raise ValueError("Verify the count, order and adapter settings of all 17 chunks first.")
    chunks = json.loads((stage / "trim-chunks.json").read_text())
    if [c["chunk"] for c in chunks] != list(range(17)):
        raise ValueError("The study input requires the full 17 contiguous chunks.")
    mates = [[stage / c[key] for c in chunks] for key in ("read1", "read2")]
    if any(not p.is_file() or "," in str(p) for reads in mates for p in reads):
        raise ValueError("Verify the per-mate files and use paths without commas.")
    out = stage / "alignment"
    out.mkdir()
    tmp = out / "all.partial.bam"
    bam = out / "all.sorted.bam"
    command = [str(binary), "-x", str(prefix), "-1", ",".join(map(str, mates[0])),
               "-2", ",".join(map(str, mates[1])), "-p", str(threads)]
    sort = [samtools, "sort", "-@", str(sort_threads), "-m", "1G",
            "-T", str(out / "sort"), "-O", "BAM", "-o", str(tmp), "-"]
    start = time.time()
    with (out / "bowtie2.log").open("wb") as align_log, (out / "sort.log").open("wb") as sort_log:
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=align_log) as proc:
            with subprocess.Popen(sort, stdin=proc.stdout, stderr=sort_log) as sorter:
                proc.stdout.close()
                sort_code = sorter.wait()
            align_code = proc.wait()
    if align_code or sort_code:
        raise RuntimeError(f"Bowtie2 returned {align_code}, samtools sort returned {sort_code}. See {out}.")
    subprocess.run([samtools, "quickcheck", "-v", str(tmp)], check=True)
    tmp.rename(bam)
    subprocess.run([samtools, "index", "-@", str(sort_threads), str(bam)], check=True)
    with (out / "flagstat.txt").open("wb") as f:
        subprocess.run([samtools, "flagstat", "-@", str(sort_threads), str(bam)], stdout=f, check=True)
    align_report = (out / "bowtie2.log").read_text()
    raw = re.search(r"^([0-9]+) reads; of these:", align_report, re.M)
    if raw is None:
        raise ValueError("Missing total from Bowtie2's alignment summary.")
    input_count = int(raw[1])
    expected = sum(c["expected_input_pairs"] for c in chunks)
    if input_count < 1 or input_count > expected:
        raise ValueError(f"Aligned {input_count} of an impossible {expected} pairs.")
    header = subprocess.check_output([samtools, "view", "-H", str(bam)], text=True)
    seqs = [x for x in header.splitlines() if x.startswith("@SQ\t")]
    if len(seqs) != 84:
        raise ValueError("Expected 84 sequences from the historical public hg19 index.")
    report = dict(status="PASS", accession="SRR30621812", starting_pairs=expected,
                  paired_after_trimming=input_count, removed_pairs=expected-input_count,
                  aligner=subprocess.check_output([str(binary), "--version"], text=True).splitlines()[0],
                  samtools=subprocess.check_output([samtools,"--version"],text=True,errors="replace").splitlines()[0],
                  command=command, sort=sort, elapsed_seconds=round(time.time()-start,2),
                  original_alignment_summary=align_report.splitlines(), bam_bytes=bam.stat().st_size,
                  bam_sha256=sha(bam), bam_index_sha256=sha(Path(str(bam)+".bai")),
                  flagstat=(out/"flagstat.txt").read_text().splitlines(), reference_sequences=len(seqs),
                  reference_dictionary_sha256=hashlib.sha256(("\n".join(seqs)+"\n").encode()).hexdigest(),
                  input_sha256=sha(stage/"SRR30621812.sra"), chunk_receipt_sha256=sha(stage/"trim-chunks.json"))
    (stage/"STUDY-ALIGNMENT.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("stage", "bowtie2", "index"):
        parser.add_argument("--"+key, required=True, type=Path)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--sort-threads", type=int, default=2)
    args=parser.parse_args()
    align(args.stage.resolve(), args.bowtie2.resolve(), args.index.resolve(), args.samtools, args.threads, args.sort_threads)
