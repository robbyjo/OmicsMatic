"""Acquire the public observational human validation sources, with no raw read or intervention inputs."""
from pathlib import Path
import argparse,hashlib,json,requests
from concurrent.futures import ThreadPoolExecutor

OA="https://pmc-oa-opendata.s3.amazonaws.com/"
Z="PMC6941955.1"
S="PMC4506483.1"
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198945/"
SRC={
 "PMC6941955.1.xml":OA+Z+"/"+Z+".xml",
 "PMC6941955.1.pdf":OA+Z+"/"+Z+".pdf",
 "41467_2019_13840_MOESM1_ESM.pdf":OA+Z+"/41467_2019_13840_MOESM1_ESM.pdf",
 "PMC4506483.1.xml":OA+S+"/"+S+".xml",
 "13059_2015_690_MOESM15_ESM.csv":OA+S+"/13059_2015_690_MOESM15_ESM.csv",
 "PMC10648415.1.xml":OA+"PMC10648415.1/PMC10648415.1.xml",
 "cells-12-02578-s001.zip":OA+"PMC10648415.1/cells-12-02578-s001.zip",
 "heart-gene-counts.gz":GEO+"suppl/GSE198945_samples.count.matrix.gz",
 "heart.csv.gz":GEO+"suppl/GSE198945_circRNA_bsj.csv.gz",
 "heart.soft.gz":GEO+"soft/GSE198945_family.soft.gz",
}
def main(root):
    ref=root/"refs";ref.mkdir(exist_ok=True,parents=True)
    def get(kv):
        name,url=kv
        r=requests.get(url,timeout=120);r.raise_for_status()
        p=ref/name
        if p.exists() and p.read_bytes()!=r.content:raise ValueError("Changed source "+url)
        if not p.exists():p.write_bytes(r.content)
        return {"name":name,"url":url,"bytes":len(r.content),"sha256":hashlib.sha256(r.content).hexdigest()}
    with ThreadPoolExecutor(max_workers=5) as pool:docs=list(pool.map(get,SRC.items()))
    (root/"source-files.json").write_text(json.dumps(docs,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("root",type=Path);main(a.parse_args().root)
