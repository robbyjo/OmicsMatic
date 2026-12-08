"""Generation-pin public study metadata and verify the shared EUR LD and previous paper inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile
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



PUBLISHED=[('41588_2026_2735_MOESM1_ESM.pdf', 'gs://fhs-data/joehanes/omicsmatic/references/gsa-mixer/P131/41588_2026_2735_MOESM1_ESM.pdf', '1796648630862577', 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM1_ESM.pdf'), ('41588_2026_2735_MOESM4_ESM.xlsx', 'gs://fhs-data/joehanes/omicsmatic/references/gsa-mixer/P131/41588_2026_2735_MOESM4_ESM.xlsx', '1796648631230371', 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM4_ESM.xlsx'), ('study-code.zip', 'gs://fhs-data/joehanes/omicsmatic/references/gsa-mixer/P131/study-code.zip', '1796648631522120', 'https://zenodo.org/api/records/21711189/files/scripts.zip/content')]
BASE="gs://fhs-data/joehanes/omicsmatic/references/lcv/P131-public-source-metadata/"
LD_URI="gs://fhs-data/joehanes/omicsmatic/references/lcv/zenodo-8182036/eur_w_ld_chr.tar.gz"
LD_GENERATION="1796737346418660"
METADATA={
  "IBS-meta.yaml":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90016001-GCST90017000/GCST90016564/GCST90016564_buildGRCh37.tsv-meta.yaml",
  "GSD-meta.yaml":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90128001-GCST90129000/GCST90128518/GCST90128518.tsv-meta.yaml",
  "MDD2025-figshare.json":"https://api.figshare.com/v2/articles/27061255/versions/5",
  "P131-factors.json":"https://api.figshare.com/v2/articles/32916761/versions/1",
  "P131-code.json":"https://zenodo.org/api/records/21711189"
}

def run(stage):
    s=session();refs=[]
    for name,uri,g,source in PUBLISHED:
        refs.append(pin(s,stage,uri,"refs/"+name,source,"Versioned P131 supplementary material and deposited archive.",g))
    for name,src in METADATA.items():
        refs.append(pin(s,stage,BASE+name,"refs/"+name,src,"Public deposit metadata only."))
    name="eur_w_ld_chr.tar.gz";local=stage/"refs"/name
    if not local.exists():
        _,_,bucket,key=LD_URI.split("/",3)
        url="https://storage.googleapis.com/storage/v1/b/"+bucket+"/o/"+quote(key,safe="")
        with s.get(url,params={"alt":"media","generation":LD_GENERATION},stream=True,timeout=90) as res:
            res.raise_for_status()
            with local.open("xb") as dst:
                for data in res.iter_content(2<<20): dst.write(data)
    refs.append(pin(s,stage,LD_URI,"refs/"+name,"https://zenodo.org/records/8182036","1000 Genomes EUR reference, 22 chromosomes.",LD_GENERATION))
    assert refs[-1]["sha256"]=="9537f00eb0d163a935aaa2cf04b358b7cf21852279b9c7925802526f6060b069"
    checked=0
    with tarfile.open(local) as ar:
        for member in ar:
            if member.isfile() and Path(member.name).name in {f"{c}.l2.ldscore.gz" for c in range(1,23)}:
                with (stage/"refs/ld"/Path(member.name).name).open("rb") as f: assert digest(f)==digest(ar.extractfile(member))
                checked+=1
    assert checked==22
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=refs,LD_chromosomes_verified=checked,
      remaining_study_inputs="Complete clinical GWASs kept privately on the authorized host. No original iPSYCH download or per-SNP output was uploaded."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
