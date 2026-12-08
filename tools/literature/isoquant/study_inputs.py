"""Recover independent young-adult C. elegans direct-RNA reads and WBcel235 reference files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import time
import subprocess
import requests

ENSEMBL="https://ftp.ensembl.org/pub/release-104/"
GENOME="Caenorhabditis_elegans.WBcel235.dna.toplevel.fa.gz"
GTF="Caenorhabditis_elegans.WBcel235.104.gtf.gz"
SOURCE={
    GENOME:ENSEMBL+"fasta/caenorhabditis_elegans/dna/"+GENOME,
    GTF:ENSEMBL+"gtf/caenorhabditis_elegans/"+GTF,
    "minimap2-v2.22.tar.gz":"https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.22",
    "Roach-runinfo.csv":"https://www.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJEB31791",
    "GSE288884.soft":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288884&targ=self&form=text&view=full",
    "GSE288885.soft":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288885&targ=self&form=text&view=full",
    "author-tree.json":"gs://fhs-data/joehanes/omicsmatic/references/isoquant/P027-study-v1/author-tree.json#1796749783580806"}
for table in (1,2,3):
    name=f"supp_gr.251314.119_Supplemental_Table_S{table}.xlsx"
    SOURCE[name]="https://pmc-oa-opendata.s3.amazonaws.com/PMC7050520.1/"+name
RUNS=("ERR3245472","ERR3245473")
N=50000


def retry(fn):
    for k in range(8):
        try:return fn()
        except (OSError,requests.RequestException,EOFError) as failure:
            if k==7:raise
            time.sleep(min(6,k+1))


def run(stage):
    refs=stage/"refs";refs.mkdir(exist_ok=True,parents=True)
    def complete(item):
        name,url=item
        p=refs/name
        if url.startswith("gs://"):
            if not p.is_file():subprocess.run(["gcloud","storage","cp",url,str(p)],check=True)
            return
        def attempt():
            with requests.get(url,timeout=(16,75),stream=True) as r:
                r.raise_for_status()
                with p.with_suffix(".partial").open("wb") as f:
                    for b in r.iter_content(1<<20):f.write(b)
                p.with_suffix(".partial").replace(p)
        if not p.is_file():retry(attempt)
    with ThreadPoolExecutor(4) as ex:list(ex.map(complete,SOURCE.items()))
    metadata={r["Run"]:r for r in csv.DictReader((refs/"Roach-runinfo.csv").open())}
    def prefix(acc):
        p=refs/(acc+".first-50000.fastq.gz")
        url="https://ftp.sra.ebi.ac.uk/vol1/fastq/"+acc[:6]+"/00"+acc[-1]+"/"+acc+"/"+acc+".fastq.gz"
        def attempt():
            with requests.get(url,headers={"Range":"bytes=0-134217727"},timeout=(14,70),stream=True) as r:
                r.raise_for_status();size=int(r.headers.get("Content-Range", "/"+r.headers.get("Content-Length","0")).split("/")[-1])
                with gzip.GzipFile(fileobj=r.raw) as inp, p.with_suffix(".partial").open("wb") as fout, gzip.GzipFile(fileobj=fout,mode="wb",filename="",mtime=0,compresslevel=1) as out:
                    for i in range(N):
                        lines=[inp.readline() for _ in range(4)]
                        if not lines[0].startswith(b"@") or not lines[2].startswith(b"+") or len(lines[1])!=len(lines[3]):raise EOFError(f"Invalid FASTQ record {i}")
                        out.writelines(lines)
                p.with_suffix(".partial").replace(p)
            return size
        if p.exists():
            source=requests.get(url,stream=True,headers={"Range":"bytes=0-0"},timeout=30);source.raise_for_status()
            size=int(source.headers["Content-Range"].split("/")[-1]);source.close()
        else:size=retry(attempt)
        h=hashlib.sha256();n=0
        with gzip.open(p,"rb") as f:
            for line in f:h.update(line);n+=1
        assert n==4*N and "young adult replicate" in metadata[acc]["LibraryName"]
        return dict(run=acc,file=p.name,raw_url=url,source_bytes=size,selected_reads=N,fastq_sha256=h.hexdigest(),library=metadata[acc]["LibraryName"])
    with ThreadPoolExecutor(2) as ex:out=list(ex.map(prefix,RUNS))
    (stage/"STUDY-INPUTS.json").write_text(json.dumps(dict(status="PASS",external_study="Roach et al. PRJEB31791, young adults, two technical replicates per original Supplemental Table 1",runs=out),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
