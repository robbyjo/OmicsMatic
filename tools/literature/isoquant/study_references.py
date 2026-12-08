"""Generation-pin published metadata, ordinary worm transcriptome controls and the associated reference files."""
import argparse
import hashlib
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote
import requests

def digest(stream):
    sha=hashlib.sha256()
    for buf in iter(lambda:stream.read(4<<20),b""):sha.update(buf)
    return sha.hexdigest()


def session():
    r=requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",headers={"Metadata-Flavor":"Google"},timeout=15)
    r.raise_for_status();s=requests.Session();s.headers["Authorization"]="Bearer "+r.json()["access_token"];return s


def pin(s,stage,uri,local,source,credit,generation=None):
    path=stage/local;size=path.stat().st_size
    with path.open("rb") as f:sha=digest(f)
    _,_,bucket,key=uri.split("/",3);ep="https://storage.googleapis.com/storage/v1/b/"+bucket+"/o/"+quote(key,safe="")
    params={"generation":generation} if generation else {}
    get=s.get(ep,params=params,timeout=40)
    if get.status_code==404 and not generation:
        url="https://storage.googleapis.com/upload/storage/v1/b/"+bucket+"/o"
        r=s.post(url,params={"uploadType":"resumable","ifGenerationMatch":0,"name":key},headers={"X-Upload-Content-Type":"application/octet-stream","X-Upload-Content-Length":str(size)},timeout=45)
        r.raise_for_status()
        with path.open("rb") as f:
            off=0
            while off<size:
                buf=f.read(32<<20);end=off+len(buf)
                put=s.put(r.headers["Location"],data=buf,headers={"Content-Range":f"bytes {off}-{end-1}/{size}"},timeout=150)
                if end<size:assert put.status_code==308,put.status_code
                else:put.raise_for_status()
                off=end
        get=s.get(ep,timeout=40)
    get.raise_for_status();m=get.json();g=m["generation"]
    assert int(m["size"])==size
    with s.get(ep,params={"alt":"media","generation":g},stream=True,timeout=150) as read:
        read.raise_for_status();assert digest(read.raw)==sha
    return dict(uri=uri,generation=g,local=local,file=path.name,bytes=size,sha256=sha,source=source,attribution=credit,complete_generation_readback=True,
                restore=["gcloud","storage","cp",uri+"#"+g,local])



from study_inputs import SOURCE,GENOME,GTF

BASE="gs://fhs-data/joehanes/omicsmatic/references/isoquant/P027-study-v1/"


def run(stage):
    inputs=json.loads((stage/"STUDY-INPUTS.json").read_bytes())["runs"]
    by_name={r["file"]:r for r in inputs}
    def store(p):
        name=p.name
        if name in by_name:
            import gzip
            item=by_name[name]
            with gzip.open(p,"rb") as f:assert digest(f)==item["fastq_sha256"]
            src=item["raw_url"];credit="Roach et al., PRJEB31791, public young-adult C. elegans direct-RNA study. First 50,000 complete FASTQ records, losslessly recompressed."
        else:
            src=SOURCE[name]
            if name.startswith("supp_gr."):credit="Roach et al., Genome Research, DOI 10.1101/gr.251314.119, unchanged original supplemental table; see published article for terms."
            elif name in (GENOME,GTF):credit="Ensembl release 104, C. elegans WBcel235 reference genome/annotation."
            elif name.startswith("GSE"):credit="NCBI GEO public study-level accession metadata."
            elif name=="author-tree.json":credit="Earlier P027 public provenance metadata. Its original source location is retained in the private historical study inventory."
            elif name=="Roach-runinfo.csv":credit="NCBI SRA public read-run metadata for Roach et al., PRJEB31791."
            elif name=="minimap2-v2.22.tar.gz":credit="Li, minimap2 v2.22 source. MIT license bundled in release."
            else:raise ValueError(name)
        return pin(session(),stage,BASE+name,"refs/"+name,src,credit)
    refs=sorted((stage/"refs").iterdir());assert len(refs)==12
    assert {p.name for p in refs}==set(SOURCE)|set(by_name)
    with ThreadPoolExecutor(4) as ex:items=list(ex.map(store,refs))
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=items),indent=2)+chr(10))

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
