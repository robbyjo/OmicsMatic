"""Recover the deposited unmodified Illumina EHv5 JSON and matched human benchmark tables."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import time
from urllib.parse import quote
import requests
import google_crc32c

API="https://storage.googleapis.com/storage/v1/b/"
ONE="str-truth-set"
TWO="str-truth-set-v2"
COLLECTION="hg38/tool_results/expansion_hunter/IlluminaExpansionHunter/"
HG002="tool_results/HG002/illumina/IlluminaEHv5/31x_coverage/"

def fetch_json(url,params=None):
    r=requests.get(url,params=params,timeout=45)
    r.raise_for_status();return r.json()

def get_exact(bucket,name):
    return fetch_json(API+bucket+"/o/"+quote(name,safe=""))

def prefix(bucket,name):
    out=[];params=dict(prefix=name,delimiter="/",maxResults=1000)
    while True:
        page=fetch_json(API+bucket+"/o",params);out.extend(page.get("items",[]))
        if "nextPageToken" not in page:return out
        params["pageToken"]=page["nextPageToken"]

def select():
    rows=[]
    for category,count in (("positive_loci",293),("negative_loci",291)):
        objs=prefix(ONE,COLLECTION+category+"/json/")
        assert len(objs)==count and all(x["name"].endswith(".json") for x in objs)
        rows.extend((category,o) for o in objs)
    objs=prefix(TWO,HG002+"json/")
    assert len(objs)==1;rows.append(("HG002",objs[0]))
    rows.extend([("tables",get_exact(ONE,"hg38/combined.results.variants.tsv.gz")),
        ("tables",get_exact(TWO,HG002+"HG002.tandem_repeat_genotypes.for_comparison.with_IlluminaEHv5_vs_Truth_columns.tsv.gz"))])
    return rows

def recover(root,spec):
    group,meta=spec;d=root/group;d.mkdir(exist_ok=True,parents=True);p=d/Path(meta["name"]).name
    for attempt in range(4):
        try:
            if not p.exists():
                temp=p.with_name(p.name+".part")
                with requests.get(meta["mediaLink"],stream=True,timeout=(25,90)) as r:
                    r.raise_for_status()
                    assert r.headers.get("x-goog-generation",meta["generation"])==meta["generation"]
                    with temp.open("wb") as o:
                        for buf in r.iter_content(1024*1024):o.write(buf)
                temp.replace(p)
            hasher=hashlib.sha256();crc=google_crc32c.Checksum();md=hashlib.md5()
            with p.open("rb") as f:
                for b in iter(lambda:f.read(1024*1024),b""):
                    md.update(b);hasher.update(b);crc.update(b)
            md5=base64.b64encode(md.digest()).decode();crc32c=base64.b64encode(crc.digest()).decode()
            if p.stat().st_size!=int(meta["size"]) or crc32c!=meta["crc32c"] or (meta.get("md5Hash") and md5!=meta["md5Hash"]):
                raise ValueError("Source checksum or size mismatch: "+p.name)
            sha=hasher.hexdigest()
            return dict(group=group,path=p.relative_to(root).as_posix(),uri="gs://"+meta["bucket"]+"/"+meta["name"],generation=meta["generation"],publisher_crc32c_base64=crc32c,publisher_md5_base64=meta.get("md5Hash"),bytes=p.stat().st_size,sha256=sha)
        except (requests.RequestException,OSError):
            if attempt==3:raise
            time.sleep(1+attempt)

def main(root,workers):
    rows=select()
    with ThreadPoolExecutor(max_workers=workers) as t:
        result=list(t.map(lambda e:recover(root,e),rows))
    for group in ("positive_loci","negative_loci","HG002"):
        (root/(group+".list")).write_text("".join(x["path"]+"\n" for x in result if x["group"]==group))
    (root/"source-inventory.json").write_text(json.dumps(result,indent=2)+"\n")
    print("Verified",len(result),"frozen source objects",sum(x["bytes"] for x in result),"bytes")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--workers",type=int,default=12)
    a=p.parse_args();main(a.root,a.workers)
