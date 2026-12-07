"""Retrieve the three public Shimao EIGENSTRAT files from OMIX007494."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import time
import http.client
import urllib.request

BASE = "https://download.cncb.ac.cn/OMIX/OMIX007494/"
# SHA-256 of the complete public files used for this comparison.
EXPECTED = {
    "OMIX007494-01.geno": (256466704, "81aa38c4a998b184a250c67c955c558ee401bb9a04723e26a7326778f8d0f200"),
    "OMIX007494-03.snp": (77679819, "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"),
    "OMIX007494-05.ind": (7549, "068cf71c36221b5726353310f594083312da37b5b3caebbe5044f67efb701a9a"),
}


def fetch(name, dest, resume):
    url = BASE + name
    for attempt in range(8):
        try:
            probe = urllib.request.Request(url, headers={"Range": "bytes=0-0"})
            with urllib.request.urlopen(probe, timeout=45) as r:
                total = int(r.headers["Content-Range"].split("/")[-1])
                if r.status != 206 or r.headers["Content-Range"] != f"bytes 0-0/{total}":
                    raise ValueError(f"Range request unsupported for {name}")
            break
        except (OSError, http.client.HTTPException):
            if attempt == 7:
                raise
            time.sleep(attempt + 1)
    if total != EXPECTED[name][0]:
        raise ValueError(f"Unexpected public file length for {name}")
    path = dest / name
    if path.exists():
        if not resume or path.is_symlink() or path.stat().st_size != total:
            raise FileExistsError(path)
        with path.open("rb") as existing:
            digest = hashlib.file_digest(existing, "sha256").hexdigest()
        if digest != EXPECTED[name][1]:
            raise ValueError(f"Existing file checksum differs from the published comparison for {name}")
        return {"name":name, "url":url, "bytes":total, "sha256":digest}
    chunk = 1024 * 1024
    temporary = dest / (name + ".download")

    def get(offset):
        stop = min(offset + chunk, total) - 1
        for attempt in range(10):
            try:
                req = urllib.request.Request(url, headers={"Range": f"bytes={offset}-{stop}"})
                with urllib.request.urlopen(req, timeout=90) as r:
                    if r.status != 206 or r.headers["Content-Range"] != f"bytes {offset}-{stop}/{total}":
                        raise ValueError(f"Unexpected range at {offset}")
                    data = r.read()
                if len(data) != stop - offset + 1:
                    raise ValueError(f"Truncated range at {offset}")
                return data
            except (OSError, ValueError, http.client.HTTPException) as error:
                if attempt == 9:
                    raise RuntimeError(f"Could not fetch {name} at {offset}") from error
                time.sleep(1 + attempt)
    digest = hashlib.sha256()
    start = 0
    if temporary.exists():
        if not resume or temporary.is_symlink():
            raise FileExistsError(temporary)
        start = temporary.stat().st_size
        if start > total or (start != total and start % chunk):
            raise ValueError("The partial file does not end at a verified range boundary")
        with temporary.open("rb") as prefix:
            while block := prefix.read(chunk):
                digest.update(block)
    with temporary.open("ab" if resume and temporary.exists() else "xb") as out, ThreadPoolExecutor(8) as pool:
        for data in pool.map(get, range(start, total, chunk)):
            digest.update(data)
            out.write(data)
    if temporary.stat().st_size != total or digest.hexdigest() != EXPECTED[name][1]:
        raise ValueError(f"Incomplete or changed public study file {name}")
    temporary.rename(path)
    return {"name": name, "url": url, "bytes": total, "sha256": digest.hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--resume",action="store_true",help="Resume a previous verified range transfer in the same directory.")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=args.resume)
    records = [fetch(name, args.out, args.resume) for name in EXPECTED]
    (args.out / "sources.json").write_text(json.dumps(records, indent=2) + "\n")
