"""Verify official generation-pinned AlphaFold2 parameters and install the two supported inference families."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import shutil
import tarfile
import time
import urllib.request

MODELS = {
    "ptm": ("alphafold_params_2021-07-14.tar","1626284264694941",3722752000,"dgTQ2ia8ocNtZNe7ibp3UQ==","download_finished.txt"),
    "multimer_v3": ("alphafold_params_colab_2022-12-06.tar","1670353853382776",4099624960,"ohk3JtDut02WFsd9EgBtBg==","download_complexes_multimer_v3_finished.txt"),
}

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as fh:
        while chunk:=fh.read(8<<20):h.update(chunk)
    return h.hexdigest()

def restore(family, cache, data):
    filename, generation, size, md5, marker=MODELS[family]
    source="https://storage.googleapis.com/download/storage/v1/b/alphafold/o/"+filename+"?alt=media&generation="+generation
    local=cache/filename
    block=32<<20
    def get(start):
        end=min(size,start+block)-1
        out=cache/(filename+"."+str(start)+".part")
        if out.exists() and out.stat().st_size==end-start+1:return out
        for attempt in range(4):
            try:
                req=urllib.request.Request(source,headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"})
                with urllib.request.urlopen(req,timeout=90) as fh, out.open("wb") as dest:
                    if fh.status!=206 or fh.headers["Content-Range"]!=f"bytes {start}-{end}/{size}":
                        raise OSError("Unexpected Google byte range")
                    shutil.copyfileobj(fh,dest,2<<20)
                if out.stat().st_size!=end-start+1:raise OSError("Incomplete Google parameter range")
                return out
            except OSError:
                if attempt==3:raise
                time.sleep(2**attempt)
    full=hashlib.md5()
    strong=hashlib.sha256()
    with ThreadPoolExecutor(6) as pool, local.open("wb") as archive:
        for part in pool.map(get,range(0,size,block)):
            with part.open("rb") as fh:
                while chunk:=fh.read(8<<20):
                    full.update(chunk);strong.update(chunk);archive.write(chunk)
            part.unlink()
    if local.stat().st_size!=size or base64.b64encode(full.digest()).decode()!=md5:
        raise ValueError("Complete original parameter archive differs from official GCS generation")
    dest=data/"params";dest.mkdir(parents=True,exist_ok=True)
    members={}
    with tarfile.open(local) as tf:
        for item in tf:
            name=Path(item.name).name
            if not re.fullmatch(r"params_model_[1-5]_"+family+r"\.npz",name):continue
            if not item.isfile():raise ValueError("Unexpected archive member")
            final=dest/name
            if final.exists():raise ValueError("Destination parameter already exists: "+name)
            with tf.extractfile(item) as src,final.open("xb") as out:shutil.copyfileobj(src,out,8<<20)
            if final.stat().st_size!=item.size:raise ValueError("Truncated model")
            members[name]={"bytes":item.size,"sha256":digest(final)}
    if len(members)!=5:raise ValueError("Original weights missing from archive")
    (dest/marker).touch()
    return {"family":family,"source":source,"uri":"gs://alphafold/"+filename,"generation":generation,
       "bytes":size,"gcs_md5":md5,"sha256":strong.hexdigest(),"full_generation_readback_verified":True,
       "parameter_files":members,"weight_license":"CC BY 4.0; AlphaFold parameters, Google DeepMind"}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--family",choices=MODELS,required=True);p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--data",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(restore(a.family,a.cache,a.data),indent=2)+"\n")
