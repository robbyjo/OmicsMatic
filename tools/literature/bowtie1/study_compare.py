"""Compare complete direct and packaged read-level outputs by original ENA read ordinal."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess

RUN=b"SRR28617935."
TOTAL=41341666

def aligned(stream):
    for line in stream:
        if line.startswith(b"@"):continue
        name,content=line.rstrip(b"\r\n").split(b"\t",1)
        yield name,content

def semantic_sam(stream):
    for name,content in aligned(stream):
        fields=content.split(b"\t")
        yield name,b"\t".join(fields[:10]+sorted(fields[10:]))

def fastq(stream):
    for header in stream:
        seq,plus,qual=stream.readline(),stream.readline(),stream.readline()
        assert header.startswith(b"@") and plus.startswith(b"+") and len(seq)==len(qual)
        yield header[1:].split()[0],header+seq+plus+qual

def compare(a,b,read,bam=False):
    values=bytearray((TOTAL+1)*32)
    flags=bytearray(TOTAL+1)
    first=0
    second=0
    with a.open("rb") as stream:
        for name,line in read(stream):
            assert name.startswith(RUN)
            i=int(name[len(RUN):])
            assert 1<=i<=TOTAL and not flags[i]
            flags[i]=1
            values[i*32:i*32+32]=hashlib.sha256(line).digest()
            first+=1
    proc=subprocess.Popen(["samtools","view",str(b)],stdout=subprocess.PIPE) if bam else None
    with (proc.stdout if proc else b.open("rb")) as stream:
        for name,line in read(stream):
            assert name.startswith(RUN)
            i=int(name[len(RUN):])
            assert 1<=i<=TOTAL and flags[i]==1 and values[i*32:i*32+32]==hashlib.sha256(line).digest(),(name,a.name,b.name)
            flags[i]=2
            second+=1
    if proc:assert proc.wait()==0
    assert first==second and 1 not in flags
    return dict(records=first,reference=hashlib.sha256(values).hexdigest(),matching_by_input_read_ID=True)

def compare_all(stage,jar):
    public_sha=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest()
    direct=stage/"direct";package=stage/"packaged"
    tables={}
    cases = [
        ("rRNA_alignments","rrna.sam","rrna/alignments.sam",aligned),
        ("depleted_FASTQ","nonrrna.fastq","rrna/unaligned.fastq",fastq),
        ("unique_transcript_alignments","transcript.sam","transcript/alignments.sam",aligned),
        ("suppressed_FASTQ","transcript-suppressed.fastq","transcript/suppressed.fastq",fastq),
        ("unmapped_FASTQ","transcript-unmapped.fastq","transcript/unaligned.fastq",fastq),
        ("unique_transcript_BAM","transcript.sam","transcriptome.bam",semantic_sam)
    ]
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = [(name,pool.submit(compare,direct/old,package/new,fmt,name=="unique_transcript_BAM")) for name,old,new,fmt in cases]
        for name,future in results:
            tables[name]=future.result()
            print(name,tables[name]["records"],flush=True)
    with (package/"read-accounting.tsv").open() as stream:
        counts={k:int(v) for k,v in next(csv.DictReader(stream,delimiter="\t")).items()}
    trim=json.loads((stage/"STUDY-TRIMMING.json").read_bytes())
    known={k:tables[key]["records"] for k,key in [
        ("rrna_aligned","rRNA_alignments"),("after_rrna","depleted_FASTQ"),("transcript_unique_best","unique_transcript_alignments"),
        ("transcript_multiple_best","suppressed_FASTQ"),("transcript_unaligned","unmapped_FASTQ")]}
    assert counts==dict(input_reads=trim["posttrim_records"],**known)
    assert counts["input_reads"]==counts["rrna_aligned"]+counts["after_rrna"]
    assert counts["after_rrna"]==counts["transcript_unique_best"]+counts["transcript_multiple_best"]+counts["transcript_unaligned"]
    with (package/"footprint-lengths.tsv").open() as stream:
        lengths={row["length_nt"]:int(row["unique_alignments"]) for row in csv.DictReader(stream,delimiter="\t")}
    codons=json.loads((stage/"STUDY-CODONS.json").read_bytes())
    assert lengths==codons["observed_length_histogram"]
    return dict(status="PASS",jar_sha256=public_sha,complete_sequencing_lane="SRR28617935",raw_records=TOTAL,
                complete_counts=counts,compared_read_streams=tables,compared_footprint_length_classes=len(lengths),
                scope="For every read, SAM fields including tags, bases and qualities were compared by original ENA read ordinal. Each FASTQ comparison covers the entire four-line record. BAM was separately decoded with samtools, with optional tags sorted by name for the BAM comparison. Header program paths and multithread emission order differ between independent invocations.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    p.add_argument("--jar",type=Path,required=True)
    a=p.parse_args()
    (a.stage/"STUDY-COMPARISON.json").write_text(json.dumps(compare_all(a.stage,a.jar),indent=2)+"\n")
