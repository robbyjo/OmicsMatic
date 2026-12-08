"""Restore published length tables and immutable measured-library prefixes for independent reanalysis."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import time
import zipfile
import concurrent.futures
import requests

PAPER="https://journals.plos.org/ploscompbiol/article/file"
BASE="https://ftp.ebi.ac.uk/pub/databases/gencode/"
LIBRARIES={"mouse1":"SRX3067383","mouse2":"SRX3067384","mcf7":"SRX3794516"}
GENCODE={"human":("Gencode_human/release_23/gencode.v23","GRCh38"),
         "mouse":("Gencode_mouse/release_M6/gencode.vM6","GRCm38")}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def fetch(url,path,nbytes=None):
    if path.exists(): return
    error=None
    for attempt in range(8):
        try:
            with requests.get(url,headers={"Range":f"bytes=0-{nbytes-1}"} if nbytes else {},stream=True,timeout=(12,90)) as r:
                r.raise_for_status()
                if nbytes: assert r.status_code==206 and r.headers["Content-Range"].startswith(f"bytes 0-{nbytes-1}/")
                with path.with_suffix(path.suffix+".partial").open("wb") as f:
                    for chunk in r.iter_content(1<<19): f.write(chunk)
            temp=path.with_suffix(path.suffix+".partial")
            if nbytes: assert temp.stat().st_size==nbytes
            temp.replace(path);return
        except (requests.RequestException,AssertionError) as e:
            error=e; time.sleep(1+attempt)
    raise RuntimeError(url) from error


def collect(root):
    d=root/"refs";d.mkdir(parents=True,exist_ok=True)
    jobs=[("paper.xml",PAPER+"?id=10.1371/journal.pcbi.1006169&type=manuscript",None,"PLOS CC BY")]
    jobs.extend([
        ("paper.pdf",PAPER+"?id=10.1371/journal.pcbi.1006169&type=printable",None,"PLOS CC BY"),
        ("figure4.png","https://journals.plos.org/ploscompbiol/article/figure/image?size=original&id=10.1371/journal.pcbi.1006169.g004",None,"PLOS CC BY")
    ])
    historic="https://raw.githubusercontent.com/LabTranslationalArchitectomics/riboWaltz/5aad01774098ed1cc5796686c9ac254d71a64e61/"
    for name in ["psites.R","frames.R","annotation.R","DESCRIPTION"]:
        jobs.append(("old-"+name,historic+("" if name=="DESCRIPTION" else "R/")+name,None,"Historical riboWaltz source, version 1.0.0"))
    jobs.extend((f"s{i:03}.docx",PAPER+f"?type=supplementary&id=10.1371/journal.pcbi.1006169.s{i:03}",None,"PLOS CC BY") for i in range(14,27))
    for series in ["GSE102318","GSE111866","GSE58321"]:
        jobs.append((series+".soft.gz",f"https://ftp.ncbi.nlm.nih.gov/geo/series/{series[:-3]}nnn/{series}/soft/{series}_family.soft.gz",None,"GEO source metadata"))
    for species,(prefix,_) in GENCODE.items():
        for label,suffix in [("all","transcripts"),("pc","pc_transcripts")]:
            jobs.append((species+"."+label+".fa.gz",BASE+prefix+"."+suffix+".fa.gz",None,"GENCODE/Ensembl reference"))
    for sample,experiment in LIBRARIES.items():
        query="https://www.ebi.ac.uk/ena/portal/api/filereport?accession="+experiment+"&result=read_run&fields=run_accession,sample_accession,fastq_ftp,fastq_md5,fastq_bytes,read_count&format=tsv"
        xp=d/(experiment+".tsv");fetch(query,xp)
        jobs.append((xp.name,query,None,"ENA source metadata"))
        rr=list(csv.DictReader(xp.open(),delimiter="\t"));assert len(rr)==1
        r=rr[0]
        jobs.append((sample+".fastq.gz.prefix", "https://"+r["fastq_ftp"],32<<20,"ENA public raw library byte range"))
    def restore(job):
        name,url,size,source=job;path=d/name;fetch(url,path,size)
        item=dict(name=name,source=url,reference=source,bytes=path.stat().st_size,sha256=sha(path))
        if size:item["range"]=f"bytes=0-{size-1}"
        return item
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        records=list(pool.map(restore,jobs))
    (root/"input-sources.json").write_text(json.dumps(records,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path)
    collect(p.parse_args().stage)
