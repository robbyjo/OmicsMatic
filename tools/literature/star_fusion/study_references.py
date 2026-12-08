"""Retain the five reusable study references and verify each exact GCS generation in full."""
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



BASE="gs://fhs-data/joehanes/omicsmatic/references/star-fusion/P227-study-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC11339615.1/"
CODE="https://github.com/tvdStichele/interval_misexpression_manuscript/tree/dbedae20b640a22c7c394a2bbc16be08505db698"
SOURCE={
    "author-tree.json":(CODE,"Vanderstichele et al., MIT; Git commit metadata."),
    "LICENSE":(CODE,"Vanderstichele et al., MIT license."),
    "mmc2.xlsx":(PMC+"mmc2.xlsx","Vanderstichele et al., CC BY 4.0. Original supplementary aggregate tables S1 through S8."),
    "edgren.xml":("https://pmc-oa-opendata.s3.amazonaws.com/PMC3091304.1/PMC3091304.1.xml","Edgren et al., Genome Biology 2011, CC BY. Original Table 1 is the external cell-line reference."),
    "hgnc_complete_set.txt":("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt?generation=1796746481508117","HGNC, CC0. Uses only approved and unambiguous previous symbols in the secondary sensitivity."),
}


def run(stage):
    def store(name):
        source,credit=SOURCE[name]
        return pin(session(),stage,BASE+name,"refs/"+name,source,credit)
    with ThreadPoolExecutor(4) as ex:
        items=list(ex.map(store,sorted(SOURCE)))
    record=dict(status="PASS",objects=items,other_sources={
        "public_P227_supplement_and_article":"The complete article and supplementary figure PDF include examples from INTERVAL. Original bytes and hashes are preserved privately. Source: "+PMC,
        "author_notebooks":"Unmodified notebooks and scripts are preserved privately; verify their Git object IDs against author-tree.json and the identified commit.",
        "cell_line_call_tables":"Eight original compressed call-table members of the public DOI 10.5281/zenodo.13363154 archive are retained privately. Full archive: gs://fhs-data/joehanes/omicsmatic/references/star-fusion/method-benchmark/cancer_cell_line_fusion_preds.zip#1796751462773115, 32715040 bytes; SHA256 5d3f1dc5fc4fd4ab34295fcb250a732097fddcf6a646afcf93dce5852fbbce54. REVIEW-REFERENCES.json records full independent readback."})
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(record,indent=2)+chr(10))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    run(p.parse_args().stage)
