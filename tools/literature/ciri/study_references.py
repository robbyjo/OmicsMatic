"""Retain the three unmodified published study references and verify each exact GCS generation in full."""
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



BASE="gs://fhs-data/joehanes/omicsmatic/references/ciri/P183-study-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12824624.1/"
REPO="https://github.com/LiChen1990/lncRNA_circRNA_eQTL/tree/532bb9334753e4c753ca92c5d8afb34ec6215a97"
SOURCE={"article.xml":PMC+"PMC12824624.1.xml","mmc1.pdf":PMC+"mmc1.pdf","mmc2.xlsx":PMC+"mmc2.xlsx"}


def run(stage):
    def store(name):
        return pin(session(),stage,BASE+name,"refs/"+name,SOURCE[name],"Chen et al., AJHG, DOI 10.1016/j.ajhg.2025.11.012. Published, unmodified material retained for noncommercial research under CC BY-NC-ND 4.0.")
    with ThreadPoolExecutor(3) as ex: items=list(ex.map(store,sorted(SOURCE)))
    names={"source.zip":"lncRNA_circRNA_identification.zip","brain.R":"all_command_figs.txt","hbcc.txt":"eQTL_mapping/HBCC.circRNA.eQTL.com.txt"}
    source={}
    for name,path in names.items():
        f=stage/"refs"/name
        with f.open("rb") as reader:
            source[name]=dict(source=REPO.replace("github.com","raw.githubusercontent.com").replace("/tree/","/")+"/"+path,sha256=digest(reader),bytes=f.stat().st_size)
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=items,private_author_source=source,
        private_scope="Unchanged study code at the cited public Git revision. No repository-wide license was identified. Retained in the private scientific archive."),indent=2)+chr(10))


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path)
    run(p.parse_args().stage)
