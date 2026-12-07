"""Create and verify immutable GCS generations for the public P035 study reference inventory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import quote,urlencode
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"cellect"))
from archive_references import Storage

BUCKET="fhs-data"
PREFIX="joehanes/omicsmatic/references/magma-celltyping/p035-v1/"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ("refs","manifest","out"):p.add_argument("--"+opt,type=Path,required=True)
    a=p.parse_args()
    source=json.loads(a.manifest.read_bytes());storage=Storage()
    def retain(r):
        n=r["name"]
        if Path(n).name!=n:raise ValueError("Unexpected source name")
        local=a.refs/n;key=PREFIX+n
        with local.open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=r["sha256"]:raise ValueError("Source changed "+n)
        endpoint="https://storage.googleapis.com/storage/v1/b/"+BUCKET+"/o/"+quote(key,safe="")
        obj=storage.request(endpoint,allowed=(404,))
        if obj is None:
            url="https://storage.googleapis.com/upload/storage/v1/b/"+BUCKET+"/o?"+urlencode({"name":key,"uploadType":"media","ifGenerationMatch":0})
            obj=storage.request(url,local.read_bytes(),allowed=(412,))
            if obj is None:obj=storage.request(endpoint)
        with obj as reply:meta=json.load(reply)
        gen=meta["generation"]
        if int(meta["size"])!=r["bytes"] or meta["name"]!=key or meta["bucket"]!=BUCKET:raise ValueError("Metadata mismatch "+n)
        with storage.request(endpoint+"?"+urlencode({"generation":gen,"alt":"media"})) as resp:
            sha=hashlib.file_digest(resp,"sha256").hexdigest()
        if sha!=r["sha256"]:raise ValueError("Complete GCS generation differs "+n)
        uri="gs://"+BUCKET+"/"+key
        return dict(**r,uri=uri,generation=gen,crc32c=meta["crc32c"],full_readback=True,restore=["gcloud","storage","cp",uri+"#"+gen,n])
    with ThreadPoolExecutor(3) as pool:objects=list(pool.map(retain,source))
    a.out.write_text(json.dumps(dict(objects=objects,count=len(objects),bytes=sum(r["bytes"] for r in objects),status="PASS"),indent=2)+"\n")
if __name__=="__main__":main()
