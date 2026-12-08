"""Protect the primary public mouse data and metadata using write-once GCS generations and full readback."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import quote
import requests

BASE="gs://fhs-data/joehanes/omicsmatic/references/tissue/P009-v1/"
SUPPLEMENT="gs://fhs-data/joehanes/omicsmatic/references/spage/P009-study-v1/41586_2024_8334_MOESM4_ESM.zip"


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


def run(root,only):
    s=session();refs=[];records=[("multi_intergrated_seurat_Dec2020.rds","https://zenodo.org/records/7145399","Buckley et al., original processed mouse SVZ RNA, CC BY 4.0."),
           ("P009-coronal-proximity.h5","https://zenodo.org/records/13883177","Sun et al., P009 measured coronal mouse MERFISH rows selected using the published proximity rule. Original counts, positions, metadata, source-row indices and derived geographic memberships. CC BY 4.0."),
           ("zenodo-7145399.json","https://zenodo.org/api/records/7145399","Public record metadata."),
           ("zenodo-13883177.json","https://zenodo.org/api/records/13883177","Public record metadata."),
           ("p009-tree.json","https://api.github.com/repos/sunericd/spatial_aging_clocks/git/trees/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c?recursive=1","Public software tree metadata.")]
    for name,source,credit in records:
        if not only or only==name:
            refs.append(pin(s,root,BASE+name,"refs/"+name,source,credit))
    if only:
        return
    refs.append(pin(s,root,SUPPLEMENT,"refs/supplement.zip","https://pmc-oa-opendata.s3.amazonaws.com/PMC11798877.1/41586_2024_8334_MOESM4_ESM.zip","Sun et al., unchanged published supplement, CC BY-NC-ND 4.0.","1796733520855016"))
    report=dict(status="PASS",objects=refs,coronal_full_source=json.loads((root/"analysis/aging_coronal.h5ad.source.json").read_bytes()),
                RNA_full_source=json.loads((root/"analysis/multi_intergrated_seurat_Dec2020.rds.source.json").read_bytes()))
    (root/"STUDY-REFERENCES.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--only");a=p.parse_args();run(a.stage,a.only)
