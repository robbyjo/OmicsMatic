"""Restore measured cancer-cell-line predictions and primary publication tables."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import time
import requests

BENCHMARK="4ba1a0c85978549c7ed4b2f72c8d3053b05b58b7"
ZENODO="13363154"


def digest(p,kind):
    with p.open("rb") as f:return hashlib.file_digest(f,kind).hexdigest()


def collect(root):
    ref=root/"refs";ref.mkdir(parents=True,exist_ok=True)
    for name in ("data","checks"): (root/name).mkdir(exist_ok=True)
    def fetch(entry):
        name,url,md5=entry;path=ref/name
        if not path.is_file():
            for i in range(5):
                try:
                    with requests.get(url,stream=True,timeout=(20,120)) as res:
                        res.raise_for_status();temp=ref/(name+".part")
                        with temp.open("wb") as out:
                            for chunk in res.iter_content(1<<20):out.write(chunk)
                        if md5 and digest(temp,"md5")!=md5:raise ValueError(name+" has incorrect MD5")
                        temp.replace(path)
                    break
                except requests.RequestException:
                    if i==4:raise
                    time.sleep(2**i)
        if md5:assert digest(path,"md5")==md5
        return dict(name=name,url=url,bytes=path.stat().st_size,sha256=digest(path,"sha256"),published_md5=md5)
    z=fetch(("record-13363154.json","https://zenodo.org/api/records/"+ZENODO,None))
    record=json.loads((ref/z["name"]).read_bytes());entries=[]
    for item in record["files"]:
        if item["key"] in ("cancer_cell_line_fusion_preds.zip","SuppTable-cancer_cell_lines.csv"):
            entries.append((item["key"],item["links"]["self"],item["checksum"].split(":")[1]))
    s3="https://pmc-oa-opendata.s3.amazonaws.com/"
    for pid,names in [("PMC6802306.1",["13059_2019_1842_MOESM1_ESM.xlsx"]),("PMC12752044.1",["12885_2025_15441_MOESM1_ESM.tsv"])]:
        for n in [pid+".xml",*names]:entries.append((n,s3+pid+"/"+n,None))
    for p in ["cancer_cell_lines/analyze_cancer_data.pl","cancer_cell_lines/progs_select.txt","cancer_cell_lines/runMe.sh","README.md"]:
        entries.append((p.replace("/","-"),"https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion_benchmarking_data/"+BENCHMARK+"/"+p,None))
    with ThreadPoolExecutor(max_workers=3) as pool:objects=list(pool.map(fetch,entries))
    (root/"source-files.json").write_text(json.dumps([z,*objects],indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("root",type=Path)
    collect(parser.parse_args().root.resolve())
