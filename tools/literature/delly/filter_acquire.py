"""Recover the published DELLY calls and GRCh38 high-confidence comparisons from EchoSV."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile
import time

import requests

RECORD = "https://zenodo.org/api/records/20086366"
NAME = "echosv_results.tar.gz"
SIZE = 9843313361
MD5 = "20577d97570cc9001a50fa1b0033671c"
BLOCK = 32 * 1024**2


def acquire(dest, workers):
    dest.mkdir(exist_ok=True, parents=True)
    target = dest / NAME
    metadata = requests.get(RECORD, timeout=45)
    metadata.raise_for_status()
    record = metadata.json()
    entry = next(f for f in record["files"] if f["key"] == NAME)
    assert entry["size"] == SIZE and entry["checksum"] == "md5:" + MD5
    (dest / "publication.json").write_bytes(metadata.content)
    fd = os.open(target, os.O_CREAT | os.O_RDWR, 0o600)
    def fetch(index):
        start = index * BLOCK
        end = min(SIZE, start + BLOCK) - 1
        sentinel = dest / (".part%d.ok" % index)
        if sentinel.is_file():
            return
        for attempt in range(5):
            try:
                with requests.get(entry["links"]["self"], params={"block": index}, headers={"Range": f"bytes={start}-{end}"}, stream=True, timeout=(15, 110)) as r:
                    assert r.status_code == 206 and r.headers["Content-Range"] == f"bytes {start}-{end}/{SIZE}", (r.status_code,str(r.headers))
                    pos = start
                    for chunk in r.iter_content(1024**2):
                        assert os.pwrite(fd, chunk, pos) == len(chunk)
                        pos += len(chunk)
                    assert pos == end+1
                sentinel.write_text(str(end-start+1))
                return
            except Exception:
                if attempt == 4:
                    raise
                time.sleep(2**attempt)
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(fetch, range((SIZE+BLOCK-1)//BLOCK)):
                pass
    finally:
        os.close(fd)
    sums = (hashlib.md5(), hashlib.sha256())
    with target.open("rb") as f:
        for block in iter(lambda: f.read(8*1024**2), b""):
            for s in sums:
                s.update(block)
    assert target.stat().st_size == SIZE and sums[0].hexdigest() == MD5
    selected = {}
    with tarfile.open(target, "r|gz") as tar:
        for item in tar:
            p = Path(item.name)
            if not item.isfile() or p.is_absolute() or ".." in p.parts:
                continue
            name = str(p).lower()
            if not ("delly" in name or (("truthset" in name or "highconfi" in name) and any(x in name for x in ("hg38","grch38","reference","h38"))) or name.endswith(".sh")):
                continue
            out = dest / "records" / p
            out.parent.mkdir(parents=True, exist_ok=True)
            with tar.extractfile(item) as src, out.open("wb") as sink:
                shutil.copyfileobj(src, sink)
            selected[str(p)] = {"bytes": out.stat().st_size,"sha256": hashlib.sha256(out.read_bytes()).hexdigest()}
    (dest / "release-members.json").write_text(json.dumps({"source": RECORD,"doi":"10.5281/zenodo.20086366","size":SIZE,"md5":MD5,"sha256":sums[1].hexdigest(),"selected":selected},indent=2)+"\n")
    print("Verified full release and extracted",len(selected),"selected supplemental files",flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",type=Path)
    cli.add_argument("--workers",type=int, default=8)
    args = cli.parse_args()
    acquire(args.output,args.workers)
