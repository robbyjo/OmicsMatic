"""Retain source data and software metadata with attributable, generation-verified restore commands."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import quote
import requests

BASE="gs://fhs-data/joehanes/omicsmatic/references/spage/P009-study-v1/"
def digest(b):return hashlib.sha256(b).hexdigest()

def files(stage):
    out={}
    for cohort in ("coronal","AGING","LPS"):
        orig=json.loads((stage/"analysis"/("samples-"+cohort+".json")).read_bytes())
        for slug in ("T-cell","OPC"):
            name=("P009-coronal-" if cohort=="coronal" else "Allen-"+cohort+"-")+slug+".h5"
            author="Sun et al., DOI 10.1038/s41586-024-08334-8, Zenodo 13883177" if cohort=="coronal" else "Allen et al., DOI 10.1016/j.cell.2022.12.010, CELLxGENE collection 31937775-0602-4e52-a799-b6acdd2bac2e"
            out[name]=(stage/"data"/name,orig["source_url"],dict(credit=author,license="CC BY 4.0",source_sha256=orig["source_sha256"],source_bytes=orig["source_bytes"],scope="Original measured values, selected cell-type rows, original row indices and metadata."))
    sources={"41586_2024_8334_MOESM4_ESM.zip":"https://pmc-oa-opendata.s3.amazonaws.com/PMC11798877.1/41586_2024_8334_MOESM4_ESM.zip",
       "tree.json":"https://api.github.com/repos/sunericd/spatial_aging_clocks/git/trees/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c?recursive=1",
       "package-tree.json":"https://api.github.com/repos/sunericd/SpatialAgingClock/git/trees/2b832f43da5c9426f246178a557d0b688e4b0546?recursive=1",
       "zenodo.json":"https://zenodo.org/api/records/13883177",
       "allen.json":"https://api.cellxgene.cziscience.com/curation/v1/collections/31937775-0602-4e52-a799-b6acdd2bac2e"}
    for n,u in sources.items():out[n]=(stage/"refs"/n,u,{"credit":"Sun et al., Nature 638, 160–171","license":"CC BY-NC-ND 4.0","scope":"Unmodified supplement."} if n.endswith(".zip") else {"scope":"Public repository metadata."})
    return out

def pin(stage,files):
    auth=requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",headers={"Metadata-Flavor":"Google"},timeout=10)
    auth.raise_for_status();session=requests.Session();session.headers["Authorization"]="Bearer "+auth.json()["access_token"]
    result=[]
    for name,entry in files.items():
        path,where,attribution=entry
        data=path.read_bytes();uri=BASE+name;key=uri.split("/",3)[3]
        endpoint="https://storage.googleapis.com/storage/v1/b/fhs-data/o/"+quote(key,safe="")
        meta=session.get(endpoint,timeout=30)
        if meta.status_code==404:
            put=session.post("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o",params={"uploadType":"media","name":key,"ifGenerationMatch":0},headers={"Content-Type":"application/octet-stream"},data=data,timeout=60)
            if put.status_code!=412:put.raise_for_status()
            meta=session.get(endpoint,timeout=30)
        meta.raise_for_status();g=meta.json()["generation"];assert g.isdigit()
        full=session.get(endpoint,params={"alt":"media","generation":g},timeout=60);full.raise_for_status();assert full.content==data
        result.append(dict(file=name,local=str(path.relative_to(stage)),source=where,attribution=attribution,uri=uri,generation=g,sha256=digest(data),bytes=len(data),complete_generation_readback=True,
                           restore=["gcloud","storage","cp",uri+"#"+g,name]))
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=result,scope="Six CC BY 4.0 measured mouse expression slices and unchanged public source metadata and supplementary archive. Includes original study attribution, raw file hashes and direct source locations. No human data or calculated age predictions."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();pin(a.stage,files(a.stage))
