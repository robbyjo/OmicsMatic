"""Retrieve bounded, immutable public GRCh38 windows spanning aggregate P174 Table S8 regions."""
import argparse,gzip,hashlib,json,urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from study_results import read

BASE="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
GEN="1575676516681666"
IDX="1575676516578189"

def prepare(rows,root):
    with urllib.request.urlopen(BASE+".fai?generation="+IDX,timeout=60) as r:
        assert r.headers["x-goog-generation"]==IDX;idx=r.read()
    index={r[0]:list(map(int,r[1:])) for r in (line.split("\t") for line in idx.decode().splitlines())}
    groups=defaultdict(list)
    for c,s,e,*_ in rows:groups[c].append((s-2,e+2))
    tasks=[]
    for c,parts in groups.items():
        chunks=[]
        for s,e in sorted(parts):
            if chunks and s<=chunks[-1][1]+16384:
                chunks[-1][1]=max(chunks[-1][1],e);chunks[-1][2].append((s,e))
            else:chunks.append([s,e,[(s,e)]])
        tasks.extend((c,*q) for q in chunks)
    def query(task):
        c,s,e,regions=task;length,offset,width,stride=index[c]
        assert 0<=s<e<=length
        pos=lambda i:offset+i//width*stride+i%width
        lo,hi=pos(s),pos(e-1)
        req=urllib.request.Request(BASE+"?generation="+GEN,headers={"Range":f"bytes={lo}-{hi}"})
        with urllib.request.urlopen(req,timeout=60) as r:
            assert r.status==206 and r.headers["x-goog-generation"]==GEN and r.headers["Content-Range"].startswith(f"bytes {lo}-{hi}/")
            buf=r.read();assert len(buf)==hi-lo+1
        seq=b"".join(buf.split()).decode().upper();assert len(seq)==e-s
        return [(f"{c}:{a}-{b}",seq[a-s:b-s]) for a,b in regions],len(buf)
    subset={};total=0
    with ThreadPoolExecutor(6) as ex:
        for values,n in ex.map(query,tasks):subset.update(values);total+=n
    assert len(subset)==len(rows)
    payload=gzip.compress(json.dumps(subset,sort_keys=True,separators=(",",":")).encode(),mtime=0)
    (root/"GRCh38-S8-windows.json.gz").write_bytes(payload)
    rec=dict(source=BASE,source_generation=GEN,index_generation=IDX,index_sha256=hashlib.sha256(idx).hexdigest(),
             windows=len(subset),requests=len(tasks),range_payload_bytes=total,retained_reference_bases=sum(map(len,subset.values())),
             sha256=hashlib.sha256(payload).hexdigest(),coordinates="0-based half-open intervals, from reported start minus two to reported stop plus two.")
    (root/"reference-window-source.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);r=p.parse_args().root;prepare(read(r/"mmc2.xlsx"),r)
