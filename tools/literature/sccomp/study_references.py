"""Pin public registry and publisher metadata, and perform a complete generation-specific readback.

This routine admits an explicit, fixed list of original metadata downloads. Raw human
matrices, fitted models, chart-derived values and sample-level files remain private.
"""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import quote

import requests

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295166/suppl/"
SOURCES = {
    "listing.txt": GEO,
    "filelist.txt": GEO+"filelist.txt",
    "zenodo.json": "https://zenodo.org/api/records/15391244",
    "P145-crossref.json": "https://api.crossref.org/works/10.1038/s41588-026-02709-5",
    "P228-crossref.json": "https://api.crossref.org/works/10.1016/j.ajhg.2025.07.020",
}
BASE = "gs://fhs-data/joehanes/omicsmatic/references/sccomp/P145-P228-v1/"


def audit(stage):
    result = []
    auth = requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",
                        headers={"Metadata-Flavor":"Google"},timeout=10)
    auth.raise_for_status()
    session=requests.Session()
    session.headers["Authorization"]="Bearer "+auth.json()["access_token"]
    for name, url in SOURCES.items():
        f=stage/"refs"/name
        if not f.is_file():
            req=requests.get(url,timeout=60)
            req.raise_for_status()
            f.write_bytes(req.content)
        payload=f.read_bytes()
        obj=BASE+name
        key=obj.split("/",3)[3]
        api="https://storage.googleapis.com/storage/v1/b/fhs-data/o/"+quote(key,safe="")
        meta=session.get(api,timeout=30)
        if meta.status_code==404:
            upload=session.post("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o",
                params={"uploadType":"media","name":key,"ifGenerationMatch":0},
                headers={"Content-Type":"application/octet-stream"},data=payload,timeout=60)
            if upload.status_code!=412:upload.raise_for_status()
            meta=session.get(api,timeout=30)
        meta.raise_for_status()
        gen=meta.json()["generation"]
        assert gen.isdigit()
        version=obj+"#"+gen
        objdata=session.get(api,params={"alt":"media","generation":gen},timeout=30)
        objdata.raise_for_status()
        verified=objdata.content
        assert payload==verified
        result.append(dict(file=name,source=url,uri=obj,generation=gen,bytes=len(verified),
                        sha256=hashlib.sha256(verified).hexdigest(),complete_generation_readback=True,
                        restore=["gcloud","storage","cp",version,name]))
    output=dict(status="PASS",objects=result,scope="Original public source metadata only. The private study archive retains the original deposited expression matrices and published documents.")
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    audit(p.parse_args().stage)
