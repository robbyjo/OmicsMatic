"""Run the original two measured HEK293 chromosome-1 pipelines and obtain a separate BWA-MEM SAM."""
import argparse
import json
from original_resources import sha
import os
from pathlib import Path
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

ROOT=Path.home()/".local/opt/omicsmatic/ciri/1.1.3"
RUNS=("SRR3479244","SRR3479243")
def main(d,reference_manifest=None):
    ref=d/"test_data/quant/chr1.fa";gtf=d/"test_data/quant/chr1.gtf";b=ROOT/"bin";cfg=d/"chr1.yml"
    cfg.write_text("name: hg19Chr1\ntools:\n"+"".join("  "+k+": "+str(b/k)+"\n" for k in ("bwa","hisat2","stringtie","samtools"))+
        "  java: /usr/bin/java\n  perl: /usr/bin/perl\nreference:\n  fasta: "+str(ref)+"\n  gtf: "+str(gtf)+"\n  bwa_index: "+str(ref)+"\n  hisat_index: "+str(ref)+"\n")
    if reference_manifest:
        reference=json.loads(reference_manifest.read_text())["references"][0]
        for name,expected in reference["members"].items():
            assert Path(name).name==name and sha(ref.parent/name)==expected
    start=time.monotonic()
    while True:
        index_log=d/"hisat-index.log"
        built=reference_manifest is not None or (index_log.is_file() and "Total time" in index_log.read_text())
        if built and all(p.is_file() for p in (d/"observed/source-manifest.json",Path(str(ref)+".sa"),Path(str(ref)+".8.ht2"))):break
        if time.monotonic()-start>3600:raise RuntimeError("Real inputs and a complete verified reference bundle are required")
        time.sleep(3)
    direct=d/"direct";direct.mkdir(exist_ok=True)
    env=dict(os.environ,PATH=str(b)+":"+os.environ["PATH"])
    def quantify(run):
        cmd=[str(b/"omicsmatic-ciriquant"),"-1",str(d/"observed"/(run+"_1.fq.gz")),"-2",str(d/"observed"/(run+"_2.fq.gz")),"--config",str(cfg),"-o",str(direct/run),"-p",run,"-t","6"]
        with (direct/(run+".log")).open("w") as log:subprocess.run(cmd,cwd=d,env=env,stdout=log,stderr=log,check=True)
    def bwa():
        run=RUNS[0]
        with (direct/"observed.sam").open("wb") as sam,(direct/"bwa.log").open("w") as log:
            subprocess.run([str(b/"bwa"),"mem","-t","6","-T","19",str(ref),str(d/"observed"/(run+"_1.fq.gz")),str(d/"observed"/(run+"_2.fq.gz"))],cwd=d,env=env,stdout=sam,stderr=log,check=True)
        cmd=["/usr/bin/perl",str(ROOT/"lib/python2.7/site-packages/libs/CIRI2.pl"),"-I",str(direct/"observed.sam"),"-O",str(direct/"measured.ciri"),"-F",str(ref),"-A",str(gtf),"-T","2"]
        with (direct/"detect.log").open("w") as log:subprocess.run(cmd,cwd=direct,stdout=log,stderr=log,check=True)
    with ThreadPoolExecutor(3) as pool:
        futures=[pool.submit(quantify,r) for r in RUNS]+[pool.submit(bwa)]
        for f in futures:f.result()
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("stage",type=Path);parser.add_argument("--reference-manifest",type=Path)
    args=parser.parse_args();main(args.stage.resolve(),args.reference_manifest)
