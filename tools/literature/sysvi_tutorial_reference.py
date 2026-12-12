"""Download the published mouse/human pancreas SysVI example, verifying its Git blob."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import Request, urlopen

REVISION = "e2958d3f18aa2971d1cb9dd7e191e998d0969678"
BLOB = "e6014c694ec1250a907b94b3565c85c7b397f16c"
NAME = "mouse-human_pancreas_subset10000.h5ad"
SIZE = 40048544
URL = f"https://raw.githubusercontent.com/theislab/cross_system_integration/{REVISION}/tutorials/data/{NAME}"


def download(directory):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / NAME
    with urlopen(Request(URL, headers={"User-Agent": "OmicsMatic-reference-validation"}), timeout=90) as source:
        data = source.read()
    if len(data) != SIZE or hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest() != BLOB:
        raise ValueError("Reference data differs from the published Git object")
    with path.open("xb") as handle:
        handle.write(data)
    sha = hashlib.sha256(data).hexdigest()
    if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise IOError("Local reference readback failed")
    return dict(url=URL, reference_name=NAME, upstream_revision=REVISION, git_blob=BLOB, bytes=SIZE, sha256=sha)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(download(args.out), indent=2))
