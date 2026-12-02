"""Verify a create-only GCS mirror and read back the original GSM9021740 controls."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from urllib.request import urlopen

FILES=("HnE_TMA9.tif.gz","b2c_TMA9_mpp0.38_prob0.1_nms0.1.h5ad.gz","filtered_feature_bc_matrix.h5.gz",
       "scalefactors_json.json.gz","tissue_positions.parquet.gz")
BASE="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9021nnn/GSM9021740/suppl/"
def main():
    p=argparse.ArgumentParser();p.add_argument("folder",type=Path);p.add_argument("prefix");p.add_argument("inventory",type=Path);a=p.parse_args()
    if not a.prefix.startswith("gs://") or a.inventory.exists():raise ValueError("Supply a GCS prefix and a new inventory")
    def one(suffix):
        name="GSM9021740_"+suffix
        path=a.folder/name
        with urlopen(BASE+name,timeout=240) as src,path.open("xb") as dst:shutil.copyfileobj(src,dst,4<<20)
        with path.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
        uri=a.prefix.rstrip("/")+"/"+name
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        gen=str(meta["generation"])
        proc=subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE)
        total=0
        h=hashlib.sha256()
        with proc.stdout as stream:
            for chunk in iter(lambda:stream.read(4<<20),b""):
                h.update(chunk);total+=len(chunk)
        if proc.wait()!=0 or h.hexdigest()!=sha or total!=path.stat().st_size or total!=int(meta["size"]):raise IOError("GCS readback mismatch: "+name)
        return name,dict(source=BASE+name,uri=uri,generation=gen,bytes=total,sha256=sha,crc32c=meta["crc32c_hash"],full_generation_readback=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        files=dict(pool.map(one,FILES))
    a.inventory.write_text(json.dumps(dict(accession="GSM9021740",files=files),indent=2)+"\n")
if __name__=="__main__":
    main()
