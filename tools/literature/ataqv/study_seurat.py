"""Retrieve the public author's compressed Seurat archive for read-only metadata inspection."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import time
import requests

URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296875/suppl/GSE296875_allwells_RNA-ATAC-jointpass-UMI1000-harmonized_WNN_azimuth.rds"


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True);p.add_argument("--resume",action="store_true");a=p.parse_args()
    a.out.mkdir(exist_ok=a.resume);fname=a.out/"study.rds"
    with requests.get(URL,headers={"Range":"bytes=0-0","Accept-Encoding":"identity"},stream=True,timeout=30) as r:
        if r.status_code!=206 or len(r.raw.read())!=1:raise ValueError("Range reads unavailable")
        size=int(r.headers["Content-Range"].split("/")[-1]);changed=r.headers["Last-Modified"]
    identity={"url":URL,"size":size,"last_modified":changed}
    pin=a.out/"identity.json"
    if a.resume:
        if not pin.is_file() or json.loads(pin.read_text())!=identity or fname.stat().st_size!=size:
            raise ValueError("Resume requires an identical source object and exact prior size")
    else:pin.write_text(json.dumps(identity)+"\n")
    fd=os.open(fname,os.O_RDWR if a.resume else os.O_RDWR|os.O_CREAT|os.O_EXCL,0o600)
    try:
        if not a.resume:os.ftruncate(fd,size)
        complete=set()
        if a.resume:
            import errno
            for lo in range(0,size,32<<20):
                hi=min(lo+(32<<20),size)
                try:
                    if os.lseek(fd,lo,os.SEEK_DATA)==lo and os.lseek(fd,lo,os.SEEK_HOLE)>=hi:complete.add(lo)
                except OSError as ex:
                    if ex.errno!=errno.ENXIO:raise
        def part(lo):
            hi=min(lo+(32<<20),size)-1
            if lo in complete:return (str(lo)+"-"+str(hi),hashlib.sha256(os.pread(fd,hi-lo+1,lo)).hexdigest())
            for attempt in range(8):
                try:
                    with requests.get(URL,headers={"Range":f"bytes={lo}-{hi}","Accept-Encoding":"identity","If-Unmodified-Since":changed},
                                      stream=True,timeout=(25,120)) as r:
                        if r.status_code in (408,429,500,502,503,504):raise requests.HTTPError("Transient HTTP "+str(r.status_code))
                        if r.status_code!=206 or r.headers.get("Last-Modified")!=changed or r.headers.get("Content-Range")!=f"bytes {lo}-{hi}/{size}":
                            raise RuntimeError(f"Unexpected range reply at {lo}: {r.status_code} {r.headers.get('Content-Range')} {r.headers.get('Last-Modified')}")
                        b=r.raw.read()
                    if len(b)!=hi-lo+1 or os.pwrite(fd,b,lo)!=len(b):raise OSError("Incomplete range")
                    return (str(lo)+"-"+str(hi),hashlib.sha256(b).hexdigest())
                except (OSError,requests.RequestException) as ex:
                    if attempt==7:raise
                    time.sleep(2**attempt)
        with ThreadPoolExecutor(6) as pool:pieces=dict(pool.map(part,range(0,size,32<<20)))
    finally:os.close(fd)
    with fname.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    report={"url":URL,"last_modified":changed,"bytes":size,"sha256":sha,"ranges":pieces,"resumed_existing_checked_ranges":len(complete),
            "reason":"File is one gzip-compressed R serialization; the assays slot precedes metadata. This public GEO object is held only for read-only metadata checks."}
    (a.out/"source.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
