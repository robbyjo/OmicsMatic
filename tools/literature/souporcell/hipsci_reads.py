"""Build a genotype-blind, known-source pool of two separately sequenced HipSci iPSC lines."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess

RUNS = {"ERR3863865": "euts_1", "ERR3863869": "nufh_3"}
CELLS = 128


def source_barcodes(cram):
    counts = Counter()
    with subprocess.Popen(["samtools","fasta","-n","-f","64",str(cram)],stdout=subprocess.PIPE) as process:
        for name in process.stdout:
            sequence = process.stdout.readline().rstrip()
            if not name.startswith(b">") or len(sequence) != 26:
                raise ValueError("Expected 10x v2 first-mate FASTA with 16-nt barcode and 10-nt UMI")
            cell = sequence[:16]
            if all(base in b"ACGT" for base in cell):
                counts[cell] += 1
        if process.wait():
            raise RuntimeError("samtools failed reading first mates")
    return sorted(counts, key=lambda b: (-counts[b], b))[:CELLS], counts


def anonymous(run, barcode):
    digest = hashlib.sha256(run.encode()+b"\t"+barcode).digest()
    # Hide origin and prevent collisions between the two barcode universes.
    alphabet = b"ACGT"
    return bytes(alphabet[(v >> shift) & 3] for v in digest[:4] for shift in (6,4,2,0)) + b"-1"


def select(source, output):
    output.mkdir()
    barcodes = {}
    emitted = {}
    truth = []
    with (output/"selected.fastq").open("xb") as out:
        for run, donor in RUNS.items():
            path = source/(run+".cram")
            chosen, frequencies = source_barcodes(path)
            if len(chosen) != CELLS:
                raise ValueError("Insufficient distinct high-read barcodes")
            mapping = {bc: anonymous(run,bc) for bc in chosen}
            for bc, name in mapping.items():
                if name in barcodes:
                    raise ValueError("Anonymous barcode collision")
                barcodes[name] = (run, bc)
                truth.append((name.decode(), donor, frequencies[bc]))
            count = 0
            with subprocess.Popen(["samtools","fastq","-n",str(path)],stdout=subprocess.PIPE) as proc:
                while True:
                    r1 = proc.stdout.readline()
                    if not r1:
                        break
                    bc_umi = proc.stdout.readline().rstrip()
                    sep1, quality1 = proc.stdout.readline(), proc.stdout.readline().rstrip()
                    r2, cdna = proc.stdout.readline(), proc.stdout.readline().rstrip()
                    sep2, quality2 = proc.stdout.readline(), proc.stdout.readline().rstrip()
                    if (not r1.startswith(b"@") or r1 != r2 or len(bc_umi)!=26 or len(quality1)!=len(bc_umi)
                            or sep1.rstrip()!=b"+" or sep2.rstrip()!=b"+" or not cdna or len(cdna)!=len(quality2)):
                        raise ValueError("Mismatched CRAM read mates or unexpected 10x v2 read lengths")
                    cell, umi = bc_umi[:16], bc_umi[16:]
                    if cell not in mapping or any(base not in b"ACGT" for base in umi):
                        continue
                    count += 1
                    rid = b"@" + mapping[cell] + b"." + umi + b"." + str(count).encode()
                    out.write(rid+b"\n"+cdna+b"\n+\n"+quality2+b"\n")
                if proc.wait():
                    raise RuntimeError("samtools failed reading paired reads")
            emitted[run] = count
    names = sorted(barcodes)
    (output/"barcodes.tsv").write_bytes(b"\n".join(names)+b"\n")
    with (output/"source-truth.tsv").open("x",newline="",encoding="utf-8") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["barcode","source_line","raw_R1_reads"])
        writer.writerows(sorted(truth))
    print(json.dumps({"prespecified_barcodes_per_run":CELLS, "selected_cDNA_read_counts":emitted},indent=2))


def align(selected, genome, star, output, threads):
    output.mkdir()
    prefix = str(output.resolve()) + "/"
    subprocess.run([str(star), "--genomeDir", str(genome), "--runThreadN", str(threads), "--readFilesIn",
                    str(selected/"selected.fastq"), "--outFileNamePrefix", prefix, "--outSAMtype","BAM","Unsorted",
                    "--outFilterMultimapNmax","1","--outSAMattributes","NH","HI","AS","nM"],check=True)
    # Attach the original UMI and hidden cell identity to each aligned cDNA. Chromosome coordinates are unchanged.
    with subprocess.Popen(["samtools","view","-h",str(output/"Aligned.out.bam")],stdout=subprocess.PIPE) as src:
        with subprocess.Popen(["samtools","sort","-@",str(threads),"-o",str(output/"tagged.bam"),"-"],stdin=subprocess.PIPE) as dst:
            for line in src.stdout:
                if line.startswith(b"@"):
                    dst.stdin.write(line)
                else:
                    barcode, umi, _ = line.split(b"\t",1)[0].split(b".")
                    dst.stdin.write(line.rstrip(b"\n")+b"\tCB:Z:"+barcode+b"\tUB:Z:"+umi+b"\n")
            dst.stdin.close()
            if dst.wait():
                raise RuntimeError("samtools sort failed")
        if src.wait():
            raise RuntimeError("samtools failed to stream the alignments")
    subprocess.run(["samtools","index",str(output/"tagged.bam")],check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    s=sub.add_parser("select")
    s.add_argument("original_crams",type=Path);s.add_argument("new_output",type=Path)
    a=sub.add_parser("align")
    a.add_argument("selected",type=Path);a.add_argument("genome",type=Path);a.add_argument("star",type=Path)
    a.add_argument("new_output",type=Path);a.add_argument("--threads",type=int,default=2)
    opt=p.parse_args()
    if opt.command=="select":
        select(opt.original_crams,opt.new_output)
    else:
        align(opt.selected,opt.genome,opt.star,opt.new_output,opt.threads)
