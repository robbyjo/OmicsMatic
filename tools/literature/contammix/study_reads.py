"""Prepare private P045 human mitochondrial read controls and upstream counts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import heapq
import json
from pathlib import Path
import subprocess

from study_authors import southern


def fasta(path):
    records = []
    for block in path.read_text().strip().split(">")[1:]:
        header, *lines = block.splitlines()
        records.append((header, "".join(lines).upper()))
    return records


def fastq_records(stream):
    while True:
        name = stream.readline()
        if not name:
            return
        seq, plus, qual = (stream.readline() for _ in range(3))
        if not name.startswith(b"@") or not plus.startswith(b"+") or len(seq) != len(qual):
            raise ValueError("Incomplete FASTQ record")
        yield name + seq + plus + qual


def capture_file(args, target, log):
    with target.open("wb") as handle:
        subprocess.run([str(a) for a in args], stdout=handle, stderr=log, check=True)


def prepare(item, args, panel, aligned_ref, authors):
    accession = item["run"]
    folder = args.inputs / accession
    # The direct identifiers are checked a second time against the ENA sample alias.
    lab_id = args.aliases[accession].lower()
    if lab_id != Path(item["source_bam"]).name.split("-")[0].lower():
        raise ValueError("ENA alias differs from the annotated BAM prefix")
    _, _, _, blunt = authors[lab_id]
    group = "blunt" if blunt else "dr"
    prepare_control(folder, args, panel, aligned_ref, folder / "MT.bam", group, trim=0)


def prepare_control(folder, args, panel, aligned_ref, source, group, trim):
    rg_bam = folder / "selected-library.bam"
    cons = folder / "consensus.fasta"
    fastq = folder / "subset.fq"
    with (folder / "preparation.log").open("wb") as log:
        filters = ["-d", "RG:" + group] if group else []
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-F", "0xF04", *filters,
                        "-o", str(rg_bam), str(source), "MT"], check=True, stderr=log)
        subprocess.run(["samtools", "index", str(rg_bam)], check=True)
        output = subprocess.check_output(["samtools", "consensus", "-a", "-m", "simple", "-r", "MT",
                    "--min-MQ", "30", "--min-BQ", "30", "-d", "3", "-c", "0.75",
                    "--show-ins", "no", "--show-del", "yes", str(rg_bam)], stderr=log).decode()
        sequence = "".join(output.splitlines()[1:]).upper().replace("*", "N")
        if len(sequence) != 16569 or set(sequence) - set("ACGTN"):
            raise ValueError("Invalid coordinate-preserving mitochondrial consensus")
        cons.write_text(">MT\n" + sequence + "\n")
        base = iter(sequence)
        aligned_consensus = "".join("-" if b == "-" else next(base) for b in aligned_ref)
        if aligned_consensus.replace("-", "") != sequence:
            raise ValueError("Consensus coordinates did not survive projection")
        msa = folder / "panel.fasta"
        with msa.open("w") as fh:
            fh.write(">MT\n" + aligned_consensus + "\n")
            for label, seq in panel:
                fh.write(">" + label + "\n" + seq + "\n")
        with subprocess.Popen(["samtools", "fastq", "-n", str(rg_bam)], stdout=subprocess.PIPE, stderr=log) as proc:
            ranked = heapq.nsmallest(args.limit, fastq_records(proc.stdout), key=lambda r: (hashlib.sha256(r).digest(), r))
            if proc.wait() != 0 or len(ranked) != args.limit:
                raise ValueError("Insufficient or invalid mitochondrial FASTQ reads")
        fastq.write_bytes(b"".join(ranked))
        subprocess.run([str(args.bwa), "index", str(cons)], stdout=log, stderr=log, check=True)
        sai = folder / "subset.sai"
        capture_file([args.bwa, "aln", "-l", "16500", "-n", "0.01", "-o", "2", cons, fastq], sai, log)
        aligned_sam = folder / "remapped.sam"
        capture_file([args.bwa, "samse", cons, sai, fastq], aligned_sam, log)
        artifact = folder / "remapped.bam"
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(artifact), str(aligned_sam)], check=True)
        counts = folder / "source.mn"
        temporary = counts.with_suffix(".partial")
        capture_file(["perl", args.original, "-bam", artifact, "-fa", msa, "-mapq", "30", "-trimBases", str(trim)], temporary, log)
        if temporary.stat().st_size < 100:
            raise ValueError("Original count output is empty")
        temporary.replace(counts)
        (folder / "control.json").write_text(json.dumps({
            "read_group": group, "selected_reads": len(ranked), "consensus_callable_bases": 16569 - sequence.count("N"),
            "upstream_mapq": 30, "upstream_baseq": None, "upstream_trim_each_end": trim,
            "notes": "Coordinate-preserving consensus uses MAPQ/BQ 30, 3 reads and 75% agreement. Reads were remapped to that consensus."
        }, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["inputs", "sources", "aliases", "workbook", "panel", "anchored", "rcrs", "bwa", "original"]:
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--limit", type=int, default=2000)
    args = p.parse_args()
    records = json.loads(args.sources.read_text())
    if isinstance(records, dict):
        records = records["P045"]["inputs"]
    args.aliases = {r["run_accession"]: r["sample_alias"] for r in json.loads(args.aliases.read_text())}
    panel = fasta(args.panel)
    aligned = fasta(args.anchored)
    aligned_ref = aligned[-1][1]
    if len(panel) != 311 or len(aligned) != 312 or aligned_ref.replace("-", "") != fasta(args.rcrs)[0][1]:
        raise ValueError("Invalid mitochondrial panel or coordinate reference")
    if any(src[0] != dst[0] or src[1].replace("-", "") != dst[1].replace("-", "")
           for src, dst in zip(panel, aligned[:-1], strict=True)):
        raise ValueError("MAFFT changed a reference sequence")
    if len({len(v) for _, v in aligned}) != 1:
        raise ValueError("Sequences in multiple alignment have unequal widths")
    _, author = southern(args.workbook)
    with ThreadPoolExecutor(2) as pool:
        futures = [pool.submit(prepare, r, args, aligned[:-1], aligned_ref, author) for r in records]
        for future in futures:
            future.result()


if __name__ == "__main__":
    main()
