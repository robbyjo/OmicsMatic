"""Restore the public P234 Whole Blood inputs and exact released author modules."""
import argparse
import hashlib
import json
import os
import shutil
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for part in iter(lambda: source.read(4 << 20), b""):
            h.update(part)
    return h.hexdigest()


def fetch(url, path, sha256, size, offset=None, total=None):
    if path.exists():
        if path.stat().st_size != size or digest(path) != sha256:
            raise ValueError("Existing file differs from the pinned source: " + str(path))
        return
    # Independent small ranges also support servers restricting very large requests.
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as staged:
        tmp = Path(staged.name)
    try:
        if offset is not None:
            intervals = [(i, min(offset+size, i+(4 << 20))-1) for i in range(offset, offset+size, 4 << 20)]
        elif size > 20 << 20:
            intervals = [(i, min(size, i+(4 << 20))-1) for i in range(0, size, 4 << 20)]
            total = size
        else:
            intervals = [(None, None)]
        with tmp.open("wb") as dest:
            for a, b in intervals:
                headers = {"User-Agent": "OmicsMatic-study-reference"}
                if a is not None:
                    headers["Range"] = f"bytes={a}-{b}"
                request_url = url
                if a is not None:
                    request_url += ("&" if "?" in url else "?") + "rangeStart=" + str(a)
                req = urllib.request.Request(request_url, headers=headers)
                with urllib.request.urlopen(req, timeout=120) as response:
                    if a == 0 and offset is None and response.status == 200:
                        shutil.copyfileobj(response, dest, 1 << 20)
                        break
                    if a is not None and (response.status != 206 or
                                          response.headers.get("Content-Range") != f"bytes {a}-{b}/{total}"):
                        raise ValueError("Source did not serve the requested verified range: " + url)
                    shutil.copyfileobj(response, dest, 1 << 20)
        if tmp.stat().st_size != size or digest(tmp) != sha256:
            raise ValueError("Downloaded input failed its published checksum: " + str(path))
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def gcs(bucket, key, generation):
    return ("https://storage.googleapis.com/download/storage/v1/b/" + bucket + "/o/"
            + urllib.parse.quote(key, safe="") + "?alt=media&generation=" + str(generation))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.receipt.read_text())
    refs = args.out / "references"
    for name, item in data["study_sources"].items():
        fetch(item["source_url"], refs / name, item["sha256"], item["bytes"])
    v = data["covariates"]
    uri = urllib.parse.urlsplit(v["uri"])
    fetch(gcs(uri.netloc, uri.path.lstrip("/"), v["generation"]), refs / "covariates.tar.gz", v["sha256"], v["bytes"])
    v = data["normalized_expression"]
    fetch(gcs(v["bucket"], v["object"], v["generation"]), refs / Path(v["member"]).name,
          v["member_sha256"], v["member_bytes"], offset=v["member_offset_bytes"], total=v["object_bytes"])
    v = data["gencode"]
    fetch(v["source_url"], refs / "gencode.v26.annotation.gtf.gz", v["sha256"], v["bytes"])
    for name in ["workflow/scripts/call_clusters.py", "workflow/scripts/residualize.py"]:
        item = data["author_files"][name]
        fetch(item["source_url"], args.out / "author-modules" / Path(name).name, item["sha256"], item["bytes"])


if __name__ == "__main__":
    main()
