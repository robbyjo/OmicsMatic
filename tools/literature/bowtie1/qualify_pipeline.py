"""Compare the packaged Ribo-seq workflow with direct Bowtie 1.3.1 on diagnostic reads."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


RRNA="GTCAAAGGGTTAACAACTACTACTGAACGATTG"
EXACT="CCTTACCGCGTTATCTCAGAAGGGCCTCTGTGA"
TIED="ATGATTCCGAACACCCTCCTCTCTGAAGGACGG"
REVERSE="ACGACACTTGGTGGGACGGTCCAGCCCCTGTAA"
ABSENT="TGTCTGAAACACTTATATCACCGGACGCGTTGG"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def run(command,log,expected=0):
    with log.open("wb") as f:
        result=subprocess.run([str(x) for x in command],stdout=f,stderr=subprocess.STDOUT)
    if result.returncode!=expected:
        raise RuntimeError(f"{command[0]} returned {result.returncode} (expected {expected}); inspect {log}")


def identifiers(path):
    if not path.exists():
        return Counter()  # The original can omit an empty side file.
    lines=path.read_text().splitlines()
    assert len(lines)%4==0
    return Counter(tuple(lines[i:i+4]) for i in range(0,len(lines),4))


def canonical_sam(line):
    fields=line.rstrip("\n").split("\t")
    return tuple(fields[:11]+sorted(fields[11:]))


def records(path):
    with path.open() as f:
        return Counter(canonical_sam(line) for line in f if not line.startswith("@"))


def prepare(a):
    seq=a.out/"transcripts.fa"
    seq.write_text(f">t1\n{EXACT}\n>t2\nA{EXACT[1:]}\n>t3\n{TIED}\n>t4\n{TIED}\n>t5\n{REVERSE}\n")
    rrna=a.out/"rrna.fa"
    rrna.write_text(f">r\n{RRNA}\n")
    for name,ref in (("rr",rrna),("tx",seq)):
        run([a.bin_dir/"bowtie-build",ref,a.out/name],a.out/(name+".build.log"))
    return a.out/"rr",a.out/"tx"


def check(a,case,rr,tx,queries,expected):
    work=a.out/case
    work.mkdir()
    source=work/"reads.fastq"
    with source.open("w") as f:
        for name,seq in queries:
            print("@"+name,seq,"+","I"*len(seq),sep="\n",file=f)
    reads=work/"input.fastq.gz"
    with gzip.open(reads,"wb") as f:
        f.write(source.read_bytes())
    exe=a.bin_dir/"bowtie"
    leftover=work/"retained.fastq"
    # On zero bytes the authentic FASTA parser emits a SAM header with no reads.
    def flag(p):
        return "-q" if p.stat().st_size else "-f"
    run([exe,flag(source),"-v","2","-k","1","--un",leftover,"--sam","--no-unal",rr,source,work/"rr.sam"],
        work/"rr.log")
    if not leftover.exists():
        leftover.touch()
    run([exe,flag(leftover),"-y","-a","-m","1","-v","2","--norc","--best","--strata","--sam","--no-unal",
         "--un",work/"un.fastq","--max",work/"max.fastq",tx,leftover,work/"tx.sam"],work/"tx.log")
    output=work/"package"
    command=["java","-jar",a.jar,"bowtie1","ribo-align","--reads",reads,"--rrna-index",rr,"--transcript-index",tx,
             "--rrna-mismatches","2","--bin-dir",a.bin_dir,"--threads","1","--bam","--out",output]
    run(command,work/"package.log")
    with (output/"read-accounting.tsv").open() as f:
        row,=csv.DictReader(f,delimiter="\t")
    values={k:int(v) for k,v in row.items()}
    assert list(values.values())==expected,(case,values,expected)
    assert records(work/"rr.sam")==records(output/"rrna"/"alignments.sam")
    assert records(work/"tx.sam")==records(output/"transcript"/"alignments.sam")
    for orig,dest in ((leftover,"rrna/unaligned.fastq"),(work/"un.fastq","transcript/unaligned.fastq"),
                      (work/"max.fastq","transcript/suppressed.fastq")):
        assert identifiers(orig)==identifiers(output/dest)
    bam=subprocess.check_output(["samtools","view",output/"transcriptome.bam"]).decode().splitlines()
    assert Counter(canonical_sam(line) for line in bam)==records(work/"tx.sam")
    if not expected[3]:
        assert (output/"WARNINGS.md").exists()
    return dict(case=case,read_accounting=values,sorted_sam_and_side_reads_match=True,
                bam_records_match=True,raw_fastq_sha256=digest(source))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("jar","bin-dir","out"):
        p.add_argument("--"+opt,required=True,type=Path)
    a=p.parse_args()
    a.out.mkdir()
    rr,tx=prepare(a)
    reverse=REVERSE.translate(str.maketrans("ACGT","TGCA"))[::-1]
    reads=[("rr",RRNA),("unique",EXACT),("unique",EXACT),("tie",TIED),("reverse",reverse),("absent",ABSENT)]
    cases=[check(a,"mixed",rr,tx,reads,[6,1,5,2,1,2]),
           check(a,"all_rrna",rr,tx,[("rr",RRNA)],[1,1,0,0,0,0]),
           check(a,"zero_input",rr,tx,[],[0,0,0,0,0,0]),
           check(a,"no_unique",rr,tx,[("tie",TIED),("reverse",reverse)],[2,0,2,0,1,1])]
    empty=a.out/"empty.fastq"
    empty.touch()
    negative=a.out/"absent-index"
    run(["java","-jar",a.jar,"bowtie1","ribo-align","--reads",empty,"--rrna-index",rr,"--transcript-index",a.out/"missing",
         "--rrna-mismatches","0","--bin-dir",a.bin_dir,"--out",negative],a.out/"negative.log",3)
    assert (negative/"WARNINGS.md").exists() and not (negative/"rrna").exists() and not (negative/"read-accounting.tsv").exists()
    report=dict(status="PASS",jar_sha256=digest(a.jar),cases=cases,
                expected_skip=dict(cause="missing transcript index after completed depletion",exit_code=3,partial_results=False))
    (a.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print("Verified four source comparisons and the second-pass skip")


if __name__=="__main__":
    main()
