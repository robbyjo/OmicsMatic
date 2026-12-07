"""Fetch the official GSA-MiXeR 2.1.1 SIF manifest and verify its complete private layer."""
import argparse
import hashlib
from pathlib import Path
import requests

REPO = "precimed/gsa-mixer_sif"
MANIFEST = "40044493c0939aa983f3740991ecc5c59c2f81274bb15ed2d97fea44a0a9fbc3"
IMAGE = "1cb86a9f1ab073443aabae6d6fcaeea79637d36f08cf7bb9474752e0d925fd28"
BYTES = 1751764992


def fetch(dest):
    url = "https://ghcr.io/v2/" + REPO
    token = requests.get("https://ghcr.io/token", params={"service": "ghcr.io", "scope": "repository:" + REPO + ":pull"}, timeout=60)
    token.raise_for_status()
    headers = {"Authorization": "Bearer " + token.json()["token"], "Accept": "application/vnd.oci.image.manifest.v1+json"}
    for ref in ("2.1.1", "sha-ab28c09"):
        r = requests.get(url + "/manifests/" + ref, headers=headers, timeout=60)
        r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest() != MANIFEST or r.json()["layers"][0]["digest"] != "sha256:" + IMAGE:
            raise ValueError("Unexpected tagged upstream manifest")
    with requests.get(url + "/blobs/sha256:" + IMAGE, headers=headers, stream=True, timeout=120) as r, dest.open("xb") as out:
        r.raise_for_status()
        d = hashlib.sha256()
        for block in r.iter_content(4 << 20):
            d.update(block)
            out.write(block)
    if d.hexdigest() != IMAGE or dest.stat().st_size != BYTES:
        raise ValueError("Official release image hash or size differs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    fetch(parser.parse_args().destination)
