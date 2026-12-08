"""Restore four bounded empirical read samples and an assembly-matched public rRNA reference."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path

import requests


def fetch(stage, limit):
    import io
    refs=stage/"refs"
    runs=[r for r in csv.DictReader((refs/"ENA-PRJNA1098719.tsv").open(),delimiter="\t")
          if r["sample_alias"] in {"GSM8196131","GSM8196132","GSM8196133","GSM8196134"}]
    assert len(runs)==4 and len({r["sample_alias"] for r in runs})==4
    def take(r):
        url="https://"+r["fastq_ftp"]
        dest=refs/(r["run_accession"]+f".first-{limit}.fastq.gz")
        def validate(inp, out=None):
            raw=hashlib.sha256()
            for i in range(limit):
                lines=[inp.readline() for _ in range(4)]
                assert lines[0].startswith(b"@") and lines[2].startswith(b"+") and len(lines[1])==len(lines[3]) and lines[1]
                b=b"".join(lines);raw.update(b)
                if out is not None:out.write(b)
            return raw
        if dest.exists():
            with gzip.open(dest,"rb") as existing:
                raw=validate(existing);assert not existing.read(1)
        else:
            import time
            part=dest.with_suffix(".partial")
            for attempt in range(10):
                try:
                    with requests.get(url,headers={"Range":"bytes=0-67108863"},stream=True,timeout=(18,55)) as res:
                        res.raise_for_status()
                        if res.status_code==206: assert int(res.headers["Content-Range"].split("/")[-1])==int(r["fastq_bytes"])
                        else: assert int(res.headers["Content-Length"])==int(r["fastq_bytes"])
                        with gzip.GzipFile(fileobj=res.raw) as inp,part.open("wb") as f,gzip.GzipFile(filename="",mode="wb",compresslevel=1,mtime=0,fileobj=f) as out:
                            raw=validate(inp,out)
                    part.replace(dest);break
                except (OSError,requests.RequestException) as failure:
                    if attempt==9:raise
                    time.sleep(min(8,attempt+1))
        return dict(run=r["run_accession"],sample=r["sample_alias"],first_complete_reads=limit,
                    source_run_reads=int(r["read_count"]),source_compressed_bytes=int(r["fastq_bytes"]),
                    source_registered_md5=r["fastq_md5"],URL=url,local=dest.name,
                    selected_fastq_sha256=raw.hexdigest(),selected_gzip_sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
    with ThreadPoolExecutor(4) as ex: results=list(ex.map(take,runs))
    u="https://ftp.ensembl.org/pub/release-114/fasta/caenorhabditis_elegans/ncrna/Caenorhabditis_elegans.WBcel235.ncrna.fa.gz"
    res=requests.get(u,timeout=60);res.raise_for_status();(refs/u.split("/")[-1]).write_bytes(res.content)
    (stage/"STUDY-RUN-SOURCES.json").write_text(json.dumps(dict(status="PASS",sample_design="First complete deposited reads of both wild-type total and both affinity-selected biological replicates, without randomization or inferred subsample-wide sampling weights.",runs=results,rRNA_source=u),indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("stage",type=Path);ap.add_argument("--limit",default=500000,type=int);a=ap.parse_args()
    fetch(a.stage,a.limit)
