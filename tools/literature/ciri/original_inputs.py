"""Recover deterministic observed paired-read prefixes from the two published human HEK293 libraries."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import time
import urllib.request

RUNS={"SRR3479244":"rRNA/RNase R depleted","SRR3479243":"rRNA depleted"}
class RangedStream(io.RawIOBase):
    """Consume only the needed prefix, rejecting interrupted or incorrectly positioned ranges."""
    def __init__(self,url):
        self.url=url; self.offset=0; self.buffer=b""; self.total=None
    def readable(self):return True
    def readinto(self,target):
        if not self.buffer:
            if self.total is not None and self.offset>=self.total:return 0
            last=self.offset+8*1024*1024-1
            if self.total is not None:last=min(last,self.total-1)
            for attempt in range(5):
                try:
                    request=urllib.request.Request(self.url,headers={"Range":f"bytes={self.offset}-{last}"})
                    with urllib.request.urlopen(request,timeout=90) as response:
                        bounds=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",response.headers["Content-Range"])
                        assert response.status==206 and bounds
                        start,end,self.total=map(int,bounds.groups())
                        self.buffer=memoryview(response.read())
                        assert start==self.offset and end==min(last,self.total-1) and len(self.buffer)==end-start+1
                    self.offset=end+1
                    break
                except Exception:
                    self.buffer=b""
                    if attempt==4:raise
                    time.sleep(1+attempt)
        n=min(len(target),len(self.buffer));target[:n]=self.buffer[:n];self.buffer=self.buffer[n:];return n

def prefix(root, run, side, count):
    url=f"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR347/00{run[-1]}/{run}/{run}_{side}.fastq.gz"
    out=root/f"{run}_{side}.fq.gz"
    if out.exists():raise FileExistsError(out)
    ids=hashlib.sha256()
    with io.BufferedReader(RangedStream(url)) as raw,gzip.GzipFile(fileobj=raw) as source,out.open("xb") as sink,gzip.GzipFile(fileobj=sink,mode="wb",mtime=0,compresslevel=2) as target:
        for _ in range(count):
            h,s,p,q=[source.readline() for i in range(4)]
            assert h.startswith(b"@") and p.startswith(b"+") and len(s)==len(q) and s.strip()
            ids.update(h.split()[0].removesuffix(b"/"+str(side).encode())+b"\n")
            target.writelines((h,s,p,q))
    return dict(run=run,condition=RUNS[run],side=side,records=count,ids_sha256=ids.hexdigest(),source=url,bytes=out.stat().st_size,sha256=hashlib.file_digest(out.open("rb"),"sha256").hexdigest())
def main():
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--pairs",type=int,default=750000);a=p.parse_args()
    a.root.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(4) as pool:rows=[f.result() for f in [pool.submit(prefix,a.root,r,s,a.pairs) for r in RUNS for s in (1,2)]]
    for r in RUNS:assert len({v["ids_sha256"] for v in rows if v["run"]==r})==1
    (a.root/"source-manifest.json").write_text(json.dumps(rows,indent=2)+"\n")
if __name__=="__main__":main()
