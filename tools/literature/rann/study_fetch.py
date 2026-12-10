"""Retrieve the two deposited coordinate products and the study's healthy mouse control, validating complete HTTP transfers."""
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request

BASE="https://ftp.ncbi.nlm.nih.gov/geo/samples/"
FILES={
"human_h5ad":"GSM9021nnn/GSM9021740/suppl/GSM9021740_b2c_TMA9_mpp0.38_prob0.1_nms0.1.h5ad.gz",
"human_grid":"GSM9021nnn/GSM9021740/suppl/GSM9021740_tissue_positions.parquet.gz",
"human_scale":"GSM9021nnn/GSM9021740/suppl/GSM9021740_scalefactors_json.json.gz",
"mouse_positions":"GSM8260nnn/GSM8260103/suppl/GSM8260103_lpbiaz_dwaght_tissue_positions_list.csv.gz",
"mouse_scale":"GSM8260nnn/GSM8260103/suppl/GSM8260103_lpbiaz_dwaght_scalefactors_json.json.gz"}
def download(item):
    key,name=item;folder=Path("source");folder.mkdir(exist_ok=True)
    dest=folder/Path(name).name;url=BASE+name
    with urllib.request.urlopen(url,timeout=120) as r, dest.open("xb") as f:
        digest=hashlib.sha256();size=0
        while chunk:=r.read(1<<20):
            size+=len(chunk);digest.update(chunk);f.write(chunk)
        if r.headers.get("Content-Length"):assert size==int(r.headers["Content-Length"])
    uncompressed=folder/(key+(".h5ad" if key=="human_h5ad" else ".parquet" if key=="human_grid" else ".csv" if key=="mouse_positions" else ".json"))
    dec=hashlib.sha256();n=0
    with gzip.open(dest,"rb") as src,uncompressed.open("xb") as f:
        while b:=src.read(1<<20):f.write(b);n+=len(b);dec.update(b)
    return dict(role=key,url=url,file=dest.name,sha256=digest.hexdigest(),bytes=size,decoded_file=uncompressed.name,decoded_bytes=n,decoded_sha256=dec.hexdigest())
if __name__=="__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as pool:items=list(pool.map(download,FILES.items()))
    Path("source/acquisition.json").write_text(json.dumps(items,indent=2)+"\n")
