"""Test direct BAM handoff from Bowtie's two-stage paper workflow to the existing riboWaltz reader."""
import argparse
from array import array
import gzip
import itertools
import csv
import json
from pathlib import Path
import subprocess
from study_sources import entries,sha
from study_codons import pearson

def compare_deposit(stage,offsets):
    deposited=array("I")
    starts={}
    with gzip.open(stage/"refs/GSM8196128_WT2_A.codon.txt.gz","rb") as src:
        for tx,rows in itertools.groupby(src,lambda line:line.partition(b"\t")[0]):
            base=len(deposited)
            deposited.extend(int(float(row.rsplit(b"\t",1)[1])) for row in rows)
            starts[tx]=(base,len(deposited)-base)
    observed=array("I",[0])*len(deposited)
    outside=0
    with (stage/"direct/transcript.sam").open("rb") as stream:
        for row in stream:
            if row.startswith(b"@"):continue
            r=row.split(b"\t")
            length=len(r[9])
            if length in offsets:
                base,size=starts[r[2]]
                codon=(int(r[3])-1+offsets[length]+3)//3
                if codon<size:observed[base+codon]+=1
                else:outside+=1
    eligible=sum(observed)
    supported=sum(x for x,y in zip(observed,deposited) if y)
    return dict(eligible=eligible,outside_reference=outside,positive_deposited_codon_reads=supported,
                fraction_on_positive_codon=supported/eligible,pearson_all_codon_positions=pearson(observed,deposited))

def run(stage,jar):
    w=stage/"handoff-final"
    w.mkdir()
    tx=entries((stage/"refs/transcripts.fa").read_bytes().splitlines())
    with (w/"annotation.tsv").open("w") as out:
        out.write("transcript\tl_utr5\tl_cds\tl_utr3\n")
        for k,s in tx.items():
            out.write(f"{k.decode()}\t21\t{len(s)-42}\t21\n")
    bam=stage/"packaged/transcriptome.bam"
    (w/"bams.tsv").write_text(f"sample\tbam\nWT2\t{bam}\n")
    with (w/"command.log").open("wb") as log:
        subprocess.run(["java","-Xmx8g","-jar",str(jar),"ribowaltz","offsets","--bams",str(w/"bams.tsv"),
            "--annotation",str(w/"annotation.tsv"),"--length-filter","custom","--min-length","27","--max-length","31",
            "--extremity","5end","--out",str(w/"offsets")],stdout=log,stderr=log,check=True)
    with (w/"offsets/offsets.tsv").open() as stream:
        offsets={int(r["length"]):int(r["corrected_offset_from_5"]) for r in csv.DictReader(stream,delimiter="\t")}
    assert sorted(offsets)==list(range(27,32))
    return dict(status="PASS",jar_sha256=sha(jar),package_BAM_sha256=sha(bam),corrected_P5_offsets_nt=offsets,
        selected_lengths_nt=[27,28,29,30,31],source_transcripts=len(tx),deposited_codon_concordance=compare_deposit(stage,offsets),
        interpretation="Applied the packaged riboWaltz reader directly to the complete lane's packaged transcript-coordinate BAM, with a declared custom length panel and 5-prime extremity. The original per-lane settings and offsets were not deposited.")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    p.add_argument("--jar",type=Path,required=True)
    a=p.parse_args();stage=a.stage.resolve()
    (stage/"STUDY-BAM-HANDOFF.json").write_text(json.dumps(run(stage,a.jar.resolve()),indent=2)+"\n")
