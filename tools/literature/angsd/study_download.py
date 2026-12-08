"""Fetch one published Shimao human BAM from the open archive with range and complete MD5 verification."""
import argparse,concurrent.futures,hashlib,json,os,re,time
from pathlib import Path
import requests
RUN="HRR1941575"
BASE="https://download.cncb.ac.cn/gsa-human/HRA008688/"
def sha(path,method):
    with path.open("rb") as f:return hashlib.file_digest(f,method).hexdigest()
def main(root):
    out=root/"high-coverage";out.mkdir(mode=0o700,exist_ok=True)
    meta=json.loads((root/"prior/prefixes/P071"/(RUN+".json")).read_bytes());url=meta["source"]["source"];assert url==BASE+RUN+"/"+RUN+".bam"
    size=int(meta["source"]["content_range"].split("/")[-1]);assert size==1153762057
    manifest=(root/"ref/p071-md5sum.txt").read_bytes()
    assert hashlib.sha256(manifest).hexdigest()=="aeba346bbdefe01baf25ee54f4a036d49143d5517b2b8dc5ab3ca03a77e843a6"
    md5=next(row.split()[0].decode() for row in manifest.splitlines() if row.split()[-1].decode().endswith("/"+RUN+".bam"))
    chunks=out/"download";chunks.mkdir(exist_ok=True);step=8<<20
    def get(rg):
        a,b=rg;p=chunks/f"{a}.part";size_range=b-a+1
        if p.exists() and p.stat().st_size==size_range:return
        for trial in range(5):
            try:
                with requests.get(url,headers={"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"},stream=True,timeout=(10,70)) as r:
                    assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {a}-{b}/{size}"
                    with p.open("wb") as f:
                        for buf in r.iter_content(1<<20):f.write(buf)
                if p.stat().st_size==size_range:return
            except (requests.RequestException,AssertionError):pass
            time.sleep(1+trial)
        raise RuntimeError(f"Public archive range unavailable: {a}-{b}")
    spans=[(i,min(i+step,size)-1) for i in range(0,size,step)]
    with concurrent.futures.ThreadPoolExecutor(6) as ex:
        futures=[ex.submit(get,s) for s in spans];errors=[]
        for f in concurrent.futures.as_completed(futures):
            try:f.result()
            except RuntimeError as e:errors.append(str(e))
        if errors:raise RuntimeError(f"{len(errors)}/{len(spans)} public ranges unavailable")
    p=out/(RUN+".bam")
    with p.open("xb") as f:
        for a,b in spans:
            f.write((chunks/f"{a}.part").read_bytes())
    assert p.stat().st_size==size and sha(p,"md5")==md5
    (out/"download.json").write_text(json.dumps(dict(status="PASS",run=RUN,bytes=size,archive_md5=md5,sha256=sha(p,"sha256"),source=url),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);main(p.parse_args().root)
