"""Mirror 158 immutable CELLECT reference objects and verify every complete GCS generation."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

from restore_reference import COMMIT, MEDIA, manifest

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/cellect/1.3.0/"


class Storage:
    def __init__(self):
        self.token = None
        self.until = 0
        self.lock = threading.Lock()

    def authorization(self):
        with self.lock:
            if self.until < time.monotonic():
                self.token = subprocess.check_output(["gcloud", "auth", "print-access-token"], text=True).strip()
                self.until = time.monotonic() + 1800
        return "Bearer " + self.token

    def request(self, url, data=None, allowed=()):
        for attempt in range(5):
            headers = {"Authorization": self.authorization(), "Content-Type": "application/octet-stream"}
            request = urllib.request.Request(url, data=data, headers=headers)
            try:
                return urllib.request.urlopen(request, timeout=180)
            except urllib.error.HTTPError as error:
                if error.code in allowed:
                    return None
                if error.code not in (408, 429, 500, 502, 503, 504) or attempt == 4:
                    raise
            except (TimeoutError, urllib.error.URLError):
                if attempt == 4:
                    raise
            time.sleep(2**attempt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--source-archive", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    entries = manifest(args.source_archive)
    if len(entries) != 158 or args.out.exists() or not 1 <= args.workers <= 12:
        raise ValueError("Supply the full 158 reference lock, 1–12 workers, and a new receipt.")
    storage = Storage()
    parsed = urllib.parse.urlsplit(PREFIX)
    api = "https://storage.googleapis.com"

    def process(row):
        relative, expected, size, inline = row
        raw = (args.reference / relative).read_bytes()
        if len(raw) != size or hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError("Release reference size or checksum mismatch: " + relative)
        md5 = base64.b64encode(hashlib.md5(raw).digest()).decode()
        name = parsed.path.lstrip("/") + relative
        uri = PREFIX + relative
        endpoint = api + "/storage/v1/b/" + parsed.netloc + "/o/" + urllib.parse.quote(name, safe="")
        response = storage.request(endpoint, allowed=(404,))
        if response is None:
            query = urllib.parse.urlencode(dict(name=name, uploadType="media", ifGenerationMatch=0))
            upload = api + "/upload/storage/v1/b/" + parsed.netloc + "/o?" + query
            response = storage.request(upload, data=raw, allowed=(412,))
            if response is None:
                response = storage.request(endpoint)
        del raw
        with response:
            metadata = json.load(response)
        generation = metadata["generation"]
        if (not generation.isdecimal() or metadata["bucket"] != parsed.netloc or metadata["name"] != name or
                int(metadata["size"]) != size or metadata["md5Hash"] != md5 or not metadata["crc32c"]):
            raise ValueError("Existing GCS generation differs from original: " + relative)
        h = hashlib.sha256()
        actual = 0
        query = urllib.parse.urlencode(dict(alt="media", generation=generation))
        with storage.request(endpoint + "?" + query) as stream:
            for block in iter(lambda: stream.read(2**20), b""):
                h.update(block)
                actual += len(block)
        if actual != size or h.hexdigest() != expected:
            raise ValueError("Pinned full object readback mismatch: " + relative)
        root = ("https://raw.githubusercontent.com/perslab/CELLECT/" + COMMIT + "/") if inline is not None else MEDIA
        print("verified", relative, generation, flush=True)
        return dict(path=relative, bytes=size, sha256=expected, source_url=root+relative, uri=uri, generation=generation,
                    gcs_crc32c=metadata["crc32c"], md5_base64=md5, full_generation_readback_verified=True,
                    restore=["gcloud","storage","cp",uri+"#"+generation,relative])

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(process, sorted(entries)))
    receipt = dict(source_commit=COMMIT, prefix=PREFIX, count=len(rows), total_bytes=sum(x["bytes"] for x in rows),
                   files=rows, full_generation_readback_verified=all(x["full_generation_readback_verified"] for x in rows))
    with args.out.open("x") as output:
        output.write(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
