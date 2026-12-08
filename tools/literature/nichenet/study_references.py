"""Generation-pin original P005 mouse study references and published, unchanged NicheNet priors."""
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



BASE="gs://fhs-data/joehanes/omicsmatic/references/nichenet/P005-study-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12823418.1/"
CODE="https://api.github.com/repos/chopralab/Lesion-remote_astrocytes_govern_microglia-mediated_white_matter_repair/git/trees/d85ec36ca82bf22ef5cd6b48e7e68f3f9b73508a?recursive=1"


def run(stage):
    records=[]
    for file in sorted((stage/"refs").iterdir()):
        name=file.name
        if not file.is_file(): continue
        if name.startswith(("41586_2025_","PMC12823418.1.")):
            src=PMC+name;credit="McCallum et al., Nature, DOI 10.1038/s41586-025-09887-y, CC BY-NC-ND 4.0; original bytes."
        elif name.startswith("GSM"):
            src="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9356nnn/GSM9356339/suppl/"+name
            credit="McCallum et al., public GEO mouse count reference GSM9356339."
        elif name=="GSE312880-filelist.tsv":
            src="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312880/suppl/filelist.txt";credit="NCBI GEO accession file listing."
        elif name=="GSE312880.soft":
            src="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312880&targ=self&form=text&view=full";credit="NCBI GEO public accession metadata."
        elif name.startswith("zenodo"):
            src="https://zenodo.org/api/records/"+name[6:-5];credit="Zenodo public deposit metadata."
        elif name.endswith(".rds"):
            rid="3260758" if name in ("ligand_target_matrix.rds","lr_network.rds") else "7074291"
            src=f"https://zenodo.org/records/{rid}/files/{name}";credit="Browaeys et al., published NicheNet model, CC BY 4.0."
            z=json.loads((stage/"refs"/("zenodo"+rid+".json")).read_bytes())
            entry=next(x for x in z["files"] if x["key"]==name)
            import hashlib
            with file.open("rb") as f:
                h=hashlib.md5()
                for chunk in iter(lambda:f.read(2<<20),b""):h.update(chunk)
            assert entry["checksum"]=="md5:"+h.hexdigest() and entry["size"]==file.stat().st_size
        elif name=="study-tree.json":
            src=CODE;credit="Original public Git tree metadata; code blobs remain source-linked."
        else: raise ValueError("Unregistered reference "+str(file))
        records.append((name,src,credit))
    def process(row):
        name,src,credit=row
        return pin(session(),stage,BASE+name,"refs/"+name,src,credit)
    with ThreadPoolExecutor(4) as workers: refs=list(workers.map(process,records))
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=refs,
         private_source_recovery="Author repository blobs without declared source license are retained privately with the commit/individual Git IDs. Restore instructions accompany the private custody record."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
