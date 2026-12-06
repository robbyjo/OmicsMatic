"""Materialize the exact public WARP OCI task images for a user-owned Cromwell local backend."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request

IMAGES = {
    "bedtools":("broad-gotc-prod/bedtools","2.27.1","327d2ba08fddd41aeb239694531d0f6ffcd0862b56cdbd6309034f90975d7dea"),
    "scatter":("broad-gotc-prod/genomes-in-the-cloud","2.5.7-2021-06-09_16-47-48Z","cf73a11b7821d90c6a371a0de7f26c77ba8fba655c0f531bde2d3127a51eda1f"),
    "gatk":("broad-gatk/gatk","4.2.2.0","32175c3c7c1fb9f5bd6650183c9c5cf26fb822dddb0cad0123d48c33124b6065"),
    "verify300":("broad-gotc-prod/verify-bam-id","1.0.0-c1cba76e979904eb69c31520a0d7f5be63c72253-1626442707","c2165ed14412b073da620e9e22baad373bc67b92448c36e333a201ded5e2a80f"),
    "verify304":("broad-gotc-prod/verify-bam-id","1.0.1-c1cba76e979904eb69c31520a0d7f5be63c72253-1639071840","c2b59ed40409a0f4c8696e7cf05f6673e964f94865d43bbdf97ec5ec671f1ecf"),
    "picard":("broad-gotc-prod/picard-cloud","2.23.8","bb9207a31bdbdd96e34623ecde44d8a45e11bcbabacb34bbf860aa99d841cfea")
}
OCI="application/vnd.oci.image."


def pull(url,target,expected,size):
    target.parent.mkdir(exist_ok=True,parents=True)
    if not target.exists():
        with tempfile.NamedTemporaryFile(dir=target.parent,delete=False) as tmp:
            filename=Path(tmp.name)
            try:
                req=urllib.request.Request(url,headers={"Accept":"application/vnd.docker.distribution.manifest.v2+json"})
                with urllib.request.urlopen(req,timeout=180) as inp:shutil.copyfileobj(inp,tmp,1<<20)
                tmp.flush()
                if (size is not None and filename.stat().st_size!=size) or digest(filename)!=expected:raise ValueError("Registry digest mismatch "+expected)
                try:os.link(filename,target)
                except FileExistsError:pass
            finally:filename.unlink(missing_ok=True)
    if size is not None and target.stat().st_size!=size:raise ValueError("Incorrect cached blob size")
    if digest(target)!=expected:raise ValueError("Incorrect cached digest")
    return target


def digest(p):
    h=sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):h.update(chunk)
    return h.hexdigest()


def dump(p,data):
    p.write_text(json.dumps(data,indent=2)+"\n")


def materialize(key,a):
    repo,tag,expected=IMAGES[key];stage=a.prefix/key
    if (stage/"RUNTIME.json").exists():return json.loads((stage/"RUNTIME.json").read_text())
    stage.mkdir(parents=True,exist_ok=True)
    base="https://us.gcr.io/v2/"+repo
    data=pull(base+"/manifests/sha256:"+expected,a.cache/(key+"-manifest.json"),expected,None).read_bytes()
    manifest=json.loads(data)
    desc=[manifest["config"],*manifest["layers"]]
    layout=a.cache/("oci-"+key);blobs=layout/"blobs/sha256";blobs.mkdir(parents=True,exist_ok=True)
    def blob(pair):
        i,r=pair;h=r["digest"].split(":")[1]
        f=pull(base+"/blobs/sha256:"+h,a.cache/"blobs"/h,h,r["size"])
        if not (blobs/h).exists():os.link(f,blobs/h)
        return dict(digest="sha256:"+h,size=r["size"],mediaType=OCI+("config.v1+json" if i==0 else "layer.v1.tar+gzip"))
    with ThreadPoolExecutor(max_workers=3) as jobs:oci=list(jobs.map(blob,enumerate(desc)))
    adapted=dict(schemaVersion=2,mediaType=OCI+"manifest.v1+json",config=oci[0],layers=oci[1:])
    payload=json.dumps(adapted,separators=(",",":")).encode();h=sha256(payload).hexdigest();(blobs/h).write_bytes(payload)
    dump(layout/"oci-layout",{"imageLayoutVersion":"1.0.0"})
    dump(layout/"index.json",dict(schemaVersion=2,manifests=[dict(mediaType=adapted["mediaType"],digest="sha256:"+h,size=len(payload),annotations={"org.opencontainers.image.ref.name":"release"})]))
    cfg=json.loads((blobs/desc[0]["digest"].split(":")[1]).read_bytes())
    if cfg["os"]!="linux" or cfg["architecture"]!="amd64":raise ValueError("Expected Linux amd64")
    with (stage/"unpack.log").open("wb") as log:
        subprocess.run([a.umoci,"unpack","--rootless","--image",str(layout)+":release",stage/"image"],stdout=log,stderr=subprocess.STDOUT,check=True)
    rec=dict(key=key,image="us.gcr.io/"+repo+":"+tag,manifest_sha256=expected,config_sha256=desc[0]["digest"].split(":")[1],
             compressed_layer_bytes=sum(r["size"] for r in desc[1:]),layers=desc[1:],environment=cfg["config"]["Env"])
    dump(stage/"RUNTIME.json",rec)
    print(f"{key} ready",flush=True)
    return rec


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,required=True);p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--umoci",type=Path,required=True);p.add_argument("--images",nargs="+",choices=list(IMAGES),default=list(IMAGES))
    a=p.parse_args();a.cache=a.cache.resolve();a.prefix=a.prefix.resolve();a.cache.mkdir(exist_ok=True,parents=True);a.prefix.mkdir(exist_ok=True,parents=True)
    if a.prefix==a.cache or a.prefix in a.cache.parents or a.cache in a.prefix.parents:raise ValueError("Separate cache/prefix required")
    with ThreadPoolExecutor(max_workers=2) as jobs:rows=list(jobs.map(lambda k:materialize(k,a),a.images))
    dump(a.prefix/"IMAGES.json",{r["image"]:r for r in rows})


if __name__=="__main__":main()
