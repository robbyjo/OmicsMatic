"""Publish immutable original Bioconductor and HTSeq reference generations, then verify complete bytes from each generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import requests
from original_runtime import SOURCES
GCS="gs://fhs-data/joehanes/omicsmatic/references/dexseq/bioc-3.23/"
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def catalog(root):
    files=[]
    for name,(v,kind,expected,md5) in SOURCES.items():
        filename=name+".tar.gz"
        if sha(root/"refs"/filename)!=expected:raise ValueError("Wrong original reference")
        files.append(("refs/"+filename,f"https://bioconductor.posit.co/packages/{v}/{kind}/src/contrib/"+filename))
    for p in sorted((root/"refs").glob("*.whl")):
        pkg,ver=p.name.split("-")[:2]
        meta=requests.get("https://pypi.org/pypi/"+pkg+"/"+ver+"/json",timeout=30);meta.raise_for_status()
        upload=next(x for x in meta.json()["urls"] if x["filename"]==p.name)
        if sha(p)!=upload["digests"]["sha256"]:raise ValueError("Unrecognized Python wheel checksum")
        files.append(("refs/"+p.name,upload["url"]))
    if len(files)!=9:raise ValueError("Expected six Bioconductor source archives and three original Python wheels")
    return files
def verify(root,item):
    name,source=item
    payload=root/name;checksum=sha(payload);uri=GCS+name
    cmd=["gcloud","storage","cp","--if-generation-match=0",str(payload),uri]
    result=subprocess.run(cmd,capture_output=True,text=True)
    if result.returncode and not any(x in result.stderr for x in ("412","conditionNotMet","precondition")):raise RuntimeError(result.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation=str(meta["generation"]);crc=meta.get("crc32c_hash",meta.get("crc32c"))
    if not crc or int(meta["size"])!=payload.stat().st_size:raise ValueError("Object mismatch: "+name)
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+generation],stdout=subprocess.PIPE) as proc:
        out=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        if proc.wait() or out!=checksum:raise ValueError("Stored generation digest differs: "+name)
    print(name,payload.stat().st_size,"verified",flush=True)
    return dict(path=name,source=source,uri=uri,generation=generation,bytes=payload.stat().st_size,sha256=checksum,crc32c=crc,full_generation_readback_verified=True,
                restore=["gcloud","storage","cp",uri+"#"+generation,name])
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();items=catalog(a.root)
    with ThreadPoolExecutor(max_workers=4) as executor:products=list(executor.map(lambda e:verify(a.root,e),items))
    a.out.write_text(json.dumps(dict(status="PASS",files=products,bytes=sum(e["bytes"] for e in products)),indent=2)+"\n")
