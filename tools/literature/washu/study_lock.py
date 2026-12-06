"""Mirror only original public study references and verify each immutable generation in full."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import threading

from google.api_core.exceptions import PreconditionFailed
from google.cloud import storage


def mirror(refs, entries, bucket, prefix):
    local=threading.local()
    def one(row):
        if not hasattr(local,"bucket"):
            local.bucket=storage.Client().bucket(bucket)
        path=refs/row["name"]
        blob=local.bucket.blob(prefix.rstrip("/")+"/"+path.name,chunk_size=16*1024**2)
        try:
            blob.reload()
        except Exception as error:
            if getattr(error,"code",None)!=404:
                raise
            try:
                blob.upload_from_filename(path,if_generation_match=0,timeout=300)
            except PreconditionFailed:
                pass
            blob.reload()
        generation=int(blob.generation)
        if blob.size!=row["bytes"]:
            raise ValueError((path,"size"))
        pinned=local.bucket.blob(blob.name,generation=generation)
        digest=hashlib.sha256()
        with pinned.open("rb",chunk_size=32*1024**2,raw_download=True) as stream:
            while block:=stream.read(8*1024**2):
                digest.update(block)
        if digest.hexdigest()!=row["sha256"]:
            raise ValueError((path,"readback"))
        uri=f"gs://{bucket}/{blob.name}"
        return dict(**row,uri=uri,generation=str(generation),crc32c=blob.crc32c,
                    full_generation_readback_verified=True,restore=["gcloud","storage","cp",f"{uri}#{generation}",path.name])
    with ThreadPoolExecutor(8) as pool:
        return list(pool.map(one,entries))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("refs",type=Path)
    ap.add_argument("manifest",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--bucket",default="fhs-data")
    ap.add_argument("--prefix",default="joehanes/omicsmatic/references/washu/public-study-v1/")
    args=ap.parse_args()
    rows=mirror(args.refs,json.loads(args.manifest.read_text()),args.bucket,args.prefix)
    args.out.write_text(json.dumps(rows,indent=2)+"\n")
