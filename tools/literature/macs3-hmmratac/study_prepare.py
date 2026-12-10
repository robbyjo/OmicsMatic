"""Validate the public SRA, recover paired reads and split into the 17 contiguous study chunks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

def prepare(stage,toolkit,threads):
    src=stage/"SRR30621812.sra";fastq=stage/"fastq";temp=stage/"fasterq-tmp";shards=stage/"shards"
    for folder in (fastq,temp,shards):folder.mkdir()
    with (stage/"vdb-validate.log").open("wb") as log:
        subprocess.run([toolkit/"vdb-validate",src],stdout=log,stderr=subprocess.STDOUT,check=True)
    with (stage/"SRA-STATS.xml").open("wb") as log:
        subprocess.run([toolkit/"sra-stat","--xml",src],stdout=log,check=True)
    with (stage/"fasterq.log").open("wb") as log:
        subprocess.run([toolkit/"fasterq-dump","--split-files","-e",str(threads),"-t",temp,"-O",fastq,src],stdout=log,stderr=subprocess.STDOUT,check=True)
    summary=(stage/"fasterq.log").read_text().replace(",","")
    if not all(s in summary for s in ("167915227","335830454")):raise ValueError("Unexpected public spot or read count.")
    def split(mate):
        pair=fastq/f"SRR30621812_{mate}.fastq"
        subprocess.run(["split","-l","40000000","-d","-a","2","--additional-suffix=.fastq",pair,shards/f"r{mate}."],check=True)
    with ThreadPoolExecutor(2) as pool:list(pool.map(split,(1,2)))
    if len(list(shards.glob("r?.??.fastq")))!=34:raise ValueError("Expected 17 ordered shard pairs.")
    (stage/"shard-count.txt").write_text("34\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--stage",type=Path,required=True);p.add_argument("--sra-bin",type=Path,required=True);p.add_argument("--threads",type=int,default=8)
    a=p.parse_args();prepare(a.stage.resolve(),a.sra_bin.resolve(),a.threads)
