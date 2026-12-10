"""Trim a complete P001 FASTQ in bounded chunks using the original Cutadapt 1.4.2 release."""
import argparse
from collections import Counter, deque
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

def trim(stage, fastq, py2, workers):
    work = stage / "prep"
    chunks = work / "chunks"
    chunks.mkdir()
    cut = work / "cutadapt-1.4.2"
    env = dict(os.environ, PYTHONPATH=str(next((cut / "build").glob("lib.*"))))
    exe = [str(py2), str(cut / "bin/cutadapt")]
    version = subprocess.check_output(exe + ["--version"], stderr=subprocess.STDOUT, env=env).decode().strip()
    assert version == "1.4.2", version
    def process(job):
        i, data = job
        raw = chunks / f"{i:05d}.fastq"
        trimmed = chunks / f"{i:05d}.cut.fastq"
        ready = chunks / f"{i:05d}.post.fastq"
        raw.write_bytes(data)
        with (chunks / f"{i:05d}.log").open("wb") as log:
            subprocess.run(exe + ["-a", "CTGTAGGCACCATCAAT", "-o", str(trimmed), str(raw)],
                           env=env, stdout=log, stderr=log,check=True)
        short = Counter()
        lengths = Counter()
        with trimmed.open("rb") as inf, ready.open("wb") as out:
            while True:
                name = inf.readline()
                if not name:break
                seq,plus,qual = (inf.readline() for _ in range(3))
                assert name.startswith(b"@") and plus.startswith(b"+") and len(seq)==len(qual)
                n=max(0,len(seq)-2)
                if n<15:
                    short[n]+=1
                else:
                    lengths[n]+=1
                    out.writelines((name,seq[1:],plus,qual[1:]))
        return ready,short,lengths
    def batches(stream):
        while True:
            data = stream.read(8<<20)
            if not data:return
            if not data.endswith(b"\n"): data+=stream.readline()
            for _ in range((-data.count(b"\n"))%4):data+=stream.readline()
            assert data.count(b"\n")%4==0
            yield data
    short, lengths = Counter(),Counter()
    h=hashlib.sha256()
    target=work/"posttrim.fastq"
    with target.open("xb") as dest, gzip.open(fastq,"rb") as stream, ThreadPoolExecutor(workers) as pool:
        jobs=deque()
        def collect_one():
            f,s,l=jobs.popleft().result()
            short.update(s)
            lengths.update(l)
            with f.open("rb") as rd:
                for chunk in iter(lambda:rd.read(1<<20),b""):
                    h.update(chunk)
                    dest.write(chunk)
        for job in enumerate(batches(stream)):
            jobs.append(pool.submit(process,job))
            if len(jobs)>=workers*2:collect_one()
        while jobs:collect_one()
    total=sum(short.values())+sum(lengths.values())
    assert total==41341666, total
    return dict(status="PASS", run="SRR28617935",sample="GSM8196128",source_records=total,
                upstream_trimmer=version,adapter="CTGTAGGCACCATCAAT",
                one_base_5prime_trim=True, declared_posttrim_min_length=15,
                dropped_by_length=dict(sorted(short.items())),posttrim_by_length=dict(sorted(lengths.items())),
                posttrim_records=sum(lengths.values()),posttrim_sha256=h.hexdigest())

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",type=Path)
    parser.add_argument("fastq",type=Path)
    parser.add_argument("--python2",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=8)
    args=parser.parse_args()
    stage=args.stage.resolve()
    summary=trim(stage,args.fastq,args.python2,args.workers)
    (stage/"STUDY-TRIMMING.json").write_text(json.dumps(summary,indent=2)+"\n")
