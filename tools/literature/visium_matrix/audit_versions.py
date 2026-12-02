"""Check the software version written into every deposited GSE334067 MEX header."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import Request, urlopen
import zlib

SERIES="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE334nnn/GSE334067/soft/GSE334067_family.soft.gz"


def audit(soft):
    records={}
    current=None
    for line in gzip.decompress(soft).decode().splitlines():
        if line.startswith("^SAMPLE = "):
            current=line.split(" = ",1)[1]
            records[current]={}
        elif current and line.startswith("!Sample_supplementary_file") and line.endswith(".matrix.mtx.gz"):
            records[current]["url"]=line.split(" = ",1)[1].replace("ftp://","https://",1)
        elif current and line.startswith("!Sample_data_processing") and "spaceranger" in line.lower():
            records[current].setdefault("processing",[]).append(line.split(" = ",1)[1])
        elif current and line.startswith("!Sample_title = "):
            records[current]["sample_title"]=line.split(" = ",1)[1]
    def inspect(r):
        name,row=r
        with urlopen(Request(row["url"],headers={"Range":"bytes=0-16383"}),timeout=60) as src:
            compressed=src.read(16384)
        text=zlib.decompressobj(16+zlib.MAX_WBITS).decompress(compressed)
        lines=text.splitlines()
        assert lines[0]==b"%%MatrixMarket matrix coordinate integer general"
        meta=json.loads(next(s for s in lines if s.startswith(b"%metadata_json:")).split(b":",1)[1])
        dims=list(map(int,next(s for s in lines if not s.startswith(b"%")).split()))
        assert len(dims)==3 and min(dims)>0
        return name,dict(row,header_version=meta["software_version"],dimensions=dims,
                         sampled_compressed_bytes=len(compressed),prefix_sha256=hashlib.sha256(compressed).hexdigest())
    with ThreadPoolExecutor(max_workers=4) as pool:checked=dict(pool.map(inspect,records.items()))
    assert len(checked)==32 and all(r["processing"] for r in checked.values())
    return dict(series=SERIES,series_sha256=hashlib.sha256(soft).hexdigest(),samples=checked,
                scope="Deposited gzip headers for 32 samples. The complete MEX and HDF5 files were compared for GSM9779857.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--soft",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    result=audit(a.soft.read_bytes())
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    from collections import Counter
    print(dict(Counter(x["header_version"] for x in result["samples"].values())))
