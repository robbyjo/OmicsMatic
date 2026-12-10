"""Recover an equal, synchronized prefix from the public ENA biological-mate FASTQs of P187."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import zlib
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from concurrent.futures import ThreadPoolExecutor

BASE = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR335/058/SRR33538858/SRR33538858_"


def read_prefix(mate, count, out):
    session=requests.Session()
    session.mount("https://",HTTPAdapter(max_retries=Retry(total=6,backoff_factor=1,status_forcelist=[429,500,502,503,504])))
    url=BASE+str(mate)+".fastq.gz"
    path=out/("mate"+str(mate)+".fastq.gz")
    decoder=zlib.decompressobj(31);residue=b"";lines=0;offset=0;blocks={};expected_size=None;modified=None
    names=hashlib.sha256();content=hashlib.sha256()
    with path.open("xb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",compresslevel=3,mtime=0) as target:
        while lines<4*count:
            end=offset+(4<<20)-1
            h={"Range":f"bytes={offset}-{end}"}
            if modified:h["If-Unmodified-Since"]=modified
            response=session.get(url,headers=h,timeout=(30,90));response.raise_for_status()
            data=response.content
            cr=response.headers["Content-Range"];size=int(cr.rsplit("/",1)[1])
            if response.status_code!=206 or cr!=f"bytes {offset}-{end}/{size}" or len(data)!=end-offset+1:
                raise ValueError("Incomplete source range "+cr)
            if expected_size and size!=expected_size:raise ValueError("ENA source size changed")
            if modified and modified!=response.headers.get("Last-Modified"):raise ValueError("ENA source changed")
            expected_size=size;modified=response.headers.get("Last-Modified")
            blocks[str(offset)+"-"+str(end)]=hashlib.sha256(data).hexdigest()
            pieces=(residue+decoder.decompress(data)).split(b"\n")
            residue=pieces.pop()
            take=min(len(pieces),4*count-lines)
            for i in range((-lines)%4,take,4):
                name=pieces[i].split(maxsplit=1)[0]
                if not name.startswith(b"@SRR33538858."):raise ValueError("Wrong or shifted ENA read identifier")
                names.update(name+b"\n")
            chunk=b"\n".join(pieces[:take])+b"\n"
            target.write(chunk);content.update(chunk);lines+=take;offset=end+1
    return {"mate":mate,"ENA":url,"ENA_total_bytes":expected_size,"last_modified":modified,"range_sha256":blocks,
            "spots":count,"ordered_spot_ID_sha256":names.hexdigest(),"recovered_uncompressed_sha256":content.hexdigest(),
            "compressed_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"compressed_bytes":path.stat().st_size}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--spots",type=int,default=1000000)
    a=p.parse_args();a.out.mkdir(exist_ok=False)
    with ThreadPoolExecutor(2) as pool:rows=list(pool.map(lambda mate:read_prefix(mate,a.spots,a.out),(1,2)))
    if rows[0]["ordered_spot_ID_sha256"]!=rows[1]["ordered_spot_ID_sha256"]:raise ValueError("Mate names disagree")
    (a.out/"READ-PREFIX.json").write_text(json.dumps({"run":"SRR33538858","experiment":"SRX28772771","well":1,"mates":rows},indent=2)+"\n")


if __name__=="__main__":
    main()
