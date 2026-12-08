"""Download immutable study sources where provided and losslessly compress public text GWASs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import time

import requests

EBI = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
WU = "https://cnsgenomics.com/data/wu_et_al_2021_nc/"
SOURCES = {
    "MDD2025": ("https://ndownloader.figshare.com/files/51487019", 232895012, True),
    "GORD": (WU + "2_GORD_summary", 647177011, False),
    "PUD": (WU + "1_PUD_summary", 640404089, False),
    "IBS": (EBI + "GCST90016001-GCST90017000/GCST90016564/GCST90016564_buildGRCh37.tsv", 668713241, False),
    "GSD": (EBI + "GCST90128001-GCST90129000/GCST90128518/GCST90128518.tsv", 2264568621, False),
}


def resumable_text(url, size, dest, tmp):
    # Long EBI transfer services occasionally refuse a new connection. Keep the
    # exact source bytes already received so a retry starts at the next byte.
    transport = dest.with_suffix(".transfer-part")
    if not transport.exists() and tmp.exists():
        with transport.open("xb") as dst, gzip.open(tmp,"rb") as src:
            try:
                for buf in iter(lambda: src.read(2<<20),b""):
                    dst.write(buf)
            except (EOFError,OSError):
                pass
    transport.touch(exist_ok=True)
    for attempt in range(20):
        start=transport.stat().st_size
        if start==size: break
        assert start<size
        try:
            with requests.get(url,headers={"Range":f"bytes={start}-{size-1}","Accept-Encoding":"identity"},stream=True,timeout=(30,180)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {start}-{size-1}/{size}"
                with transport.open("ab") as f:
                    for chunk in r.iter_content(2<<20): f.write(chunk)
        except requests.RequestException:
            time.sleep(min(35,2**attempt))
    assert transport.stat().st_size==size
    sha,md5=hashlib.sha256(),hashlib.md5()
    with transport.open("rb") as src,tmp.open("wb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,compresslevel=1,mtime=0) as out:
        for data in iter(lambda:src.read(4<<20),b""):
            sha.update(data);md5.update(data);out.write(data)
    return sha,md5


def fetch(stage, name):
    url, size, source_gz = SOURCES[name]
    dest = stage / "refs" / (name + ".tsv.gz")
    receipt = stage / "analysis" / (name + ".source.json")
    if receipt.exists():
        assert dest.is_file()
        return
    step = 8 << 20
    ranges = list(range(0, size, step))
    def piece(start):
        end = min(start + step, size) - 1
        for attempt in range(7):
            try:
                r = requests.get(url, headers={"Range":f"bytes={start}-{end}", "Accept-Encoding":"identity"}, timeout=(30,100))
                r.raise_for_status()
                assert r.status_code == 206 and r.headers["Content-Range"] == f"bytes {start}-{end}/{size}"
                assert len(r.content) == end - start + 1
                return r.content
            except (requests.RequestException, AssertionError) as err:
                if attempt == 6: raise
                time.sleep(min(30, 2**attempt))
    sha, md5 = hashlib.sha256(), hashlib.md5()
    tmp = dest.with_suffix(".partial")
    if name in {"IBS","GSD"}:
        sha,md5=resumable_text(url,size,dest,tmp)
    else:
        with tmp.open("wb") as raw:
            out = raw if source_gz else gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=1, mtime=0)
            with ThreadPoolExecutor(4) as pool:
                # Bound prefetched bytes even when a single early range stalls.
                for offset in range(0,len(ranges),8):
                    for data in pool.map(piece,ranges[offset:offset+8]):
                        out.write(data); sha.update(data); md5.update(data)
            if out is not raw: out.close()
    if name == "MDD2025":
        assert md5.hexdigest() == "2b02d6123ecd7fdb12f82314c19c4952"
    os.replace(tmp, dest)
    with gzip.open(dest, "rt") as f:
        header = f.readline().rstrip()
        while header.startswith("##"): header = f.readline().rstrip()
    with dest.open("rb") as handle: file_hash=hashlib.file_digest(handle,"sha256").hexdigest()
    receipt.write_text(json.dumps(dict(source=url, source_bytes=size, source_sha256=sha.hexdigest(),
        source_md5=md5.hexdigest(), local=dest.name, local_bytes=dest.stat().st_size, local_sha256=file_hash,
        source_already_gzipped=source_gz, first_content_header=header),indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser();parser.add_argument("stage",type=Path);parser.add_argument("names",nargs="+",choices=list(SOURCES))
    args=parser.parse_args(); os.umask(0o077)
    with ThreadPoolExecutor(min(3,len(args.names))) as pool: list(pool.map(lambda n:fetch(args.stage,n),args.names))
