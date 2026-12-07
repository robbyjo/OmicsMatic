"""Retrieve the P035 public GWAS, cited LD panel, gene coordinates and study supplement with source checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import time
from urllib.request import Request, urlopen

FIGSHARE="https://api.figshare.com/v2/articles/30359017/versions/1"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/"
MAGMA_COMMIT="dbaa4ff9e17853a1a82131666e5a1549b28a9baf"


def retrieve(refs,name,url,size=None,md5=None):
    path=refs/name
    path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        temp=path.with_suffix(path.suffix+".part")
        for attempt in range(5):
            try:
                with urlopen(Request(url,headers={"User-Agent":"OmicsMatic-study"}),timeout=180) as response, temp.open("wb") as dest:
                    shutil.copyfileobj(response,dest,1024*1024)
                if size is not None and temp.stat().st_size!=size: raise IOError("Incomplete download "+name)
                temp.replace(path)
                break
            except OSError:
                if attempt==4: raise
                time.sleep(2**attempt)
    if size is not None and path.stat().st_size!=size: raise ValueError("Size mismatch "+name)
    with path.open("rb") as f:
        if md5 is not None and hashlib.file_digest(f,"md5").hexdigest()!=md5: raise ValueError("Source MD5 mismatch "+name)
    with path.open("rb") as f: sha=hashlib.file_digest(f,"sha256").hexdigest()
    return dict(name=name,url=url,bytes=path.stat().st_size,sha256=sha,published_md5=md5)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--refs",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
    args=a.parse_args()
    initial=retrieve(args.refs,"figshare-v1.json",FIGSHARE)
    fig=json.loads((args.refs/"figshare-v1.json").read_bytes())
    items=[(name,PMC+name,size,None) for name,size in [("41586_2025_9820_MOESM1_ESM.pdf",13295157),
           ("41586_2025_9820_MOESM3_ESM.xlsx",3271298),("PMC12779569.1.xml",624275)]]
    for f in fig["files"]:
        if not f["name"].startswith("Sensitivity") and (f["name"].endswith(".tsv.gz") or f["name"].startswith("CDG3_README")):
            items.append((f["name"],f["download_url"],f["size"],f["computed_md5"]))
    items.append(("NCBI37.3.gene.loc",f"https://raw.githubusercontent.com/cadeleeuw/MAGMA/{MAGMA_COMMIT}/auxiliary/NCBI37.3.gene.loc",None,None))
    items.append(("g1000_eur.zip","https://zenodo.org/records/24716621/files/g1000_eur.zip",None,"b1d7683fad0b02a9b3e5c192b5e2a9c3"))
    items.append(("adult_human_20221007_Pool_Clean.agg.loom",
                  "https://www.dropbox.com/scl/fi/tptj8x85e2cxqeycfiuv2/adult_human_20221007_Pool_Clean.agg.loom?rlkey=ou88fbu0exgn6okh4h3hrqfub&st=4p0jfd91&dl=1",307900862,None))
    items.append(("Siletti-README.md","https://raw.githubusercontent.com/linnarsson-lab/adult-human-brain/2b5aa12dffb8cc1bcb3979c409cb6ac907546b2e/README.md",None,None))
    for name in ("cluster_annotation.xlsx","dissections.xlsx"):
        items.append((name,"https://raw.githubusercontent.com/linnarsson-lab/adult-human-brain/2b5aa12dffb8cc1bcb3979c409cb6ac907546b2e/tables/"+name,None,None))
    with ThreadPoolExecutor(5) as workers:
        result=list(workers.map(lambda it:retrieve(args.refs,*it),items))
    args.out.write_text(json.dumps([initial,*result],indent=2)+"\n")


if __name__=="__main__":
    main()
