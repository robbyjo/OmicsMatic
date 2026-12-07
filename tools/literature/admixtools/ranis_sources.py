"""Recover the public EIGENSTRAT input archived for the Ranis study (P025)."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

API = "https://edmond.mpg.de/api/"
METADATA = API + "datasets/:persistentId/versions/1.0?persistentId=doi:10.17617/3.EGKV28"
EXPECTED = {"all_ind.manifesto.no_sing.geno":254137, "all_ind.manifesto.no_sing.snp":254138,
            "all_ind.manifesto.no_sing.ind":254139, "get_input_for_admixtools.pl":254136}


def recover_file(args):
    obj, dest=args
    entry=obj["dataFile"]
    name=entry["filename"]
    if obj["restricted"] or EXPECTED[name]!=entry["id"] or entry["checksum"]["type"]!="MD5":
        raise ValueError("Unexpected deposited source: "+name)
    url=API+"access/datafile/"+str(entry["id"])
    target=dest/name
    sha=hashlib.sha256()
    md5=hashlib.md5()
    count=0
    with urllib.request.urlopen(url,timeout=150) as remote, target.open("xb") as f:
        while block:=remote.read(1<<20):
            count+=len(block)
            sha.update(block)
            md5.update(block)
            f.write(block)
    if count!=entry["filesize"] or md5.hexdigest()!=entry["checksum"]["value"]:
        raise ValueError("Incomplete file or failed publisher checksum: "+name)
    return dict(name=name,source_url=url,id=entry["id"],bytes=count,md5=md5.hexdigest(),sha256=sha.hexdigest())


def run(dest):
    with urllib.request.urlopen(METADATA,timeout=60) as stream:
        data=json.load(stream)["data"]
    if {f["dataFile"]["filename"] for f in data["files"]}!=set(EXPECTED):
        raise ValueError("Publisher inventory changed")
    dest.mkdir()
    with ThreadPoolExecutor(4) as pool:
        files=list(pool.map(recover_file,[(item,dest) for item in data["files"]]))
    return dict(doi="10.17617/3.EGKV28",release="1.0",metadata=METADATA,license=data["license"]["rightsIdentifier"],files=files)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--record",type=Path,required=True)
    a=p.parse_args()
    a.record.write_bytes((json.dumps(run(a.out),indent=2)+"\n").encode())
