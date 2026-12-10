"""Quantify the unspecified rRNA mismatch limit on the first 100,000 post-trimming reads."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

def run(stage,jar):
    root=stage/"sensitivity"
    root.mkdir()
    reads=root/"first-100000.fastq"
    supply=set()
    with (stage/"prep/posttrim.fastq").open("rb") as src,reads.open("wb") as dst:
        for _ in range(100000):
            block=[src.readline() for _ in range(4)]
            assert block[0].startswith(b"@") and block[-1]
            supply.add(block[0][1:].split()[0])
            dst.writelines(block)
    assert len(supply)==100000
    previous=set()
    results=[]
    for v in range(4):
        d=root/str(v)
        d.mkdir()
        sam=d/"rrna.sam"
        with (d/"direct.log").open("wb") as log:
            subprocess.run(["bowtie","-p","2","-k","1","-v",str(v),"--sam","--no-unal",
                str(stage/"direct-index/rrna"),str(reads),str(sam)],stdout=log,stderr=log,check=True)
            subprocess.run(["java","-Xmx2g","-jar",str(jar),"bowtie1","ribo-align","--reads",str(reads),
                "--rrna-index",str(stage/"direct-index/rrna"),"--transcript-index",str(stage/"direct-index/transcripts"),
                "--rrna-mismatches",str(v),"--threads","2","--out",str(d/"package")],stdout=log,stderr=log,check=True)
        def records(file):
            with file.open("rb") as inf:return {row.split(b"\t",1)[0]:row for row in inf if not row.startswith(b"@")}
        direct=records(sam)
        packaged=records(d/"package/rrna/alignments.sam")
        assert direct==packaged and previous<=direct.keys()<=supply
        with (d/"package/read-accounting.tsv").open() as inf:
            counts={k:int(n) for k,n in next(csv.DictReader(inf,delimiter="\t")).items()}
        assert counts["input_reads"]==len(supply) and counts["rrna_aligned"]==len(direct)
        results.append(dict(rrna_mismatches=v,additional_rrna_reads_over_preceding_limit=len(set(direct)-previous),
                            counts=counts,all_direct_packaged_rrna_records_equal=True))
        previous=set(direct)
    return dict(status="PASS",design="First 100,000 complete reads of SRR28617935 after identical historical trimming and the disclosed 15-nt floor. Transcript parameters held fixed.",
                input_sha256=hashlib.file_digest(reads.open("rb"),"sha256").hexdigest(),
                jar_sha256=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest(),cases=results,
                interpretation="The paper omitted the rRNA mismatch setting. Increasing the threshold changes which authentic study reads reach transcript alignment.")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    p.add_argument("--jar",required=True,type=Path)
    a=p.parse_args()
    stage=a.stage.resolve()
    (stage/"STUDY-SENSITIVITY.json").write_text(json.dumps(run(stage,a.jar.resolve()),indent=2)+"\n")
