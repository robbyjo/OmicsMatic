"""Collect the authors' 1000 Genomes Phase 3 ADMIXTURE example at a pinned revision."""
import argparse
import hashlib
import io
import json
import tarfile
import urllib.request
import zipfile
from pathlib import Path

REPO = "ramachandran-lab/pong"
REV = "bd5f65a9904cabfff7cbeddaecd72875f1b2e5b2"
PREFIX = "example_data_1kG-p3/"


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "OmicsMatic-reference-validation"})
    with urllib.request.urlopen(req, timeout=90) as response:
        return response.read()


def collect(destination):
    tree = json.loads(get(f"https://api.github.com/repos/{REPO}/git/trees/{REV}?recursive=1"))
    if tree["truncated"]:
        raise ValueError("Incomplete upstream source tree")
    files = {x["path"]: x for x in tree["tree"] if x["type"] == "blob" and x["path"].startswith(PREFIX)}
    if len(files) != 63 or sum(name.endswith(".Q") for name in files) != 59:
        raise ValueError("Unexpected example data inventory")
    archive = get(f"https://codeload.github.com/{REPO}/tar.gz/{REV}")
    members = {}
    inventory = {}
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
        for name, item in sorted(files.items()):
            member = tar.getmember(f"pong-{REV}/{name}")
            if not member.isfile() or member.size != item["size"]:
                raise ValueError(f"Expected a regular source file for {name}")
            data = tar.extractfile(member).read()
            blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
            if blob != item["sha"]:
                raise ValueError(f"Git blob mismatch for {name}")
            key = name.removeprefix(PREFIX)
            members[key] = data
            inventory[key] = dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest(), git_blob=blob)
    mapped = [line.split("\t")[2] for line in members["pong_filemap"].decode().splitlines()]
    extras = sorted(set(k for k in members if k.endswith(".Q")) - set(mapped))
    if len(set(mapped)) != 56 or any(k not in members for k in mapped) or len(extras) != 3:
        raise ValueError("Unexpected replicate map or supplementary matrices")
    with zipfile.ZipFile(destination, "x") as bundle:
        for name, data in sorted(members.items()):
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            bundle.writestr(info, data)
    with zipfile.ZipFile(destination) as bundle:
        if set(bundle.namelist()) != set(members) or any(bundle.read(k) != v for k, v in members.items()):
            raise ValueError("Reference ZIP readback mismatch")
    return dict(repository=f"https://github.com/{REPO}/tree/{REV}/{PREFIX.rstrip('/')}", revision=REV,
                bundle_bytes=destination.stat().st_size, bundle_sha256=hashlib.sha256(destination.read_bytes()).hexdigest(),
                mapped_q_files=len(mapped), additional_q_files=extras, members=inventory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--inventory", required=True, type=Path)
    args = parser.parse_args()
    manifest = collect(args.out)
    with args.inventory.open("x", encoding="utf-8") as out:
        json.dump(manifest, out, indent=2)
        out.write("\n")
