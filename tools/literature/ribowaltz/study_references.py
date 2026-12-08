"""Generation-pin the unchanged P001 worm study references and bounded empirical read prefixes."""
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



BASE="gs://fhs-data/joehanes/omicsmatic/references/ribowaltz/P001-study-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC13043293.1/"


def run(stage):
    fetch=json.loads((stage/"STUDY-RUN-SOURCES.json").read_bytes())
    prefixes={r["local"]:r for r in fetch["runs"]}
    def store(path):
        name=path.name
        if name.startswith(("41586_2025_", "PMC13043293.1.")):
            url=PMC+name;credit="Lee et al., Nature, DOI 10.1038/s41586-025-10058-2. Unchanged original, CC BY-NC-ND 4.0."
        elif name.endswith("codon.txt.gz"):
            acc=name.split("_")[0]
            url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8196nnn/{acc}/suppl/{name}"
            credit="Lee et al., GSE263661, unchanged deposited C. elegans codon count table."
        elif name.endswith(".soft"):
            url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={name[:-5]}&targ=self&form=text&view=full"
            credit="NCBI GEO public accession metadata."
        elif name in prefixes:
            r=prefixes[name];url=r["URL"]
            with path.open("rb") as handle:assert digest(handle)==r["selected_gzip_sha256"]
            credit="ENA, public PRJNA1098719. First 500,000 complete original FASTQ records in release order, losslessly recompressed. Full deposited file MD5 and selected plain-file SHA256 in STUDY-RUN-SOURCES.json."
        elif name.startswith("Caenorhabditis_elegans"):
            url=fetch["rRNA_source"];credit="Ensembl release 114 WBcel235 noncoding RNA FASTA, unchanged original."
        elif name=="GSE263661-filelist.txt":
            url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263661/suppl/filelist.txt";credit="NCBI GEO public deposit file listing."
        elif name=="ENA-PRJNA1098719.tsv":
            with path.open() as f: fields=f.readline().strip().split(chr(9))
            url="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1098719&result=read_run&fields="+",".join(fields)+"&format=tsv"
            credit="European Nucleotide Archive public run metadata, registered full-file MD5s and byte counts."
        elif name=="cutadapt-1.4.2.tar.gz":
            p=requests.get("https://pypi.org/pypi/cutadapt/1.4.2/json",timeout=30);p.raise_for_status()
            row=next(x for x in p.json()["urls"] if x["filename"]==name);url=row["url"]
            assert hashlib.sha256(path.read_bytes()).hexdigest()==row["digests"]["sha256"]
            credit="Cutadapt original 1.4.2 PyPI source distribution, terms and notice in the archive."
        else:raise ValueError(name)
        return pin(session(),stage,BASE+name,"refs/"+name,url,credit)
    files=sorted((stage/"refs").iterdir())
    assert len(files)==38 and all(p.is_file() and not p.is_symlink() for p in files)
    with ThreadPoolExecutor(4) as ex:out=list(ex.map(store,files))
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=out),indent=2)+chr(10))

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
