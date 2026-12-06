"""Restore the vendor's complete, checksum-verified mouse STAR index and annotation with bounded HTTPS ranges."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import shutil
import tarfile
import time
import urllib.request

URL = "https://demo.stomicsdb.tech/STOmics_Reference_Released/Transcriptome/reference-data-mouse.tar.gz"
SIZE = 29889185987
MD5 = "67c79da93b3575b31c7a97fe6e2f17f0"
CHUNK = 32 << 20


def restore(cache,archive,seed=None,seed_bytes=0):
    cache.mkdir(parents=True,exist_ok=True)
    if seed_bytes and (seed is None or seed.stat().st_size < seed_bytes):
        raise ValueError("Incomplete existing reference prefix")
    if not 0 <= seed_bytes < SIZE:raise ValueError("Invalid existing prefix length")
    def get(start):
        end = min(start+CHUNK,SIZE)-1
        target = cache/f"{start}-{end}"
        if target.exists() and target.stat().st_size == end-start+1:return target
        partial = target.with_suffix(".part")
        request = urllib.request.Request(URL,headers={"User-Agent":"curl/8.5.0","Range":f"bytes={start}-{end}"})
        for attempt in range(5):
            try:
                with urllib.request.urlopen(request,timeout=90) as response, partial.open("wb") as output:
                    if response.status != 206 or response.headers.get("Content-Range") != f"bytes {start}-{end}/{SIZE}":
                        raise ValueError("Invalid HTTP interval identity")
                    shutil.copyfileobj(response,output,2<<20)
                if partial.stat().st_size != end-start+1:raise ValueError("Invalid returned byte count")
                os.replace(partial,target)
                return target
            except (OSError,ValueError):
                if attempt == 4:raise
                time.sleep(2**attempt)
    with ThreadPoolExecutor(8) as pool:
        pieces=list(pool.map(get,range(seed_bytes,SIZE,CHUNK)))
    temp=archive.with_suffix(".assembling")
    with temp.open("xb") as out:
        if seed_bytes:
            with seed.open("rb") as src:
                remain=seed_bytes
                while remain:
                    data=src.read(min(8<<20,remain))
                    if not data:raise ValueError("Truncated reference prefix")
                    out.write(data)
                    remain-=len(data)
        for piece in pieces:
            with piece.open("rb") as f:shutil.copyfileobj(f,out,8<<20)
    with temp.open("rb") as f:
        if temp.stat().st_size != SIZE or hashlib.file_digest(f,"md5").hexdigest() != MD5:
            raise ValueError("Publisher size/MD5 mismatch")
    if archive.exists():raise FileExistsError(archive)
    temp.rename(archive)


def unpack(archive,destination):
    destination.mkdir(exist_ok=False)
    with tarfile.open(archive,"r|gz") as bundle:
        for member in bundle:
            parts=Path(member.name).parts
            if parts[:1] not in ((),("Mus_musculus_index",)) or ".." in parts or not (member.isdir() or member.isfile()):
                raise ValueError("Unexpected mouse reference member: "+member.name)
            bundle.extract(member,destination,filter="data")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("cache","archive","unpack","seed"):
        parser.add_argument("--"+name,type=Path,required=name in ("cache","archive"))
    parser.add_argument("--seed-bytes",type=int,default=0)
    args=parser.parse_args()
    restore(args.cache,args.archive,args.seed,args.seed_bytes)
    if args.unpack:unpack(args.archive,args.unpack)
