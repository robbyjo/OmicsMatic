"""Freeze and restore the published, ten-person GERMLINE 1.5.3 test data."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from install_original import ARCHIVE_SHA, MEMBERS, URL, member, release

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/germline-ibd/1.5.3/official-ceu22/"


def keep(path, data):
    if path.exists():
        if path.read_bytes() != data:
            raise FileExistsError("Existing file differs: " + str(path))
    else:
        with path.open("xb") as out:
            out.write(data)


def fetch(uri, generation):
    return subprocess.check_output(["gcloud", "storage", "cat", uri + "#" + str(generation)])


def freeze(folder, manifest):
    records = {}
    with release() as archive:
        for item, digest in MEMBERS.items():
            name = Path(item).name
            path = folder / name
            data = member(archive, item, digest)
            keep(path, data)
            uri = PREFIX + name
            cmd = ["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri]
            copy = subprocess.run(cmd, capture_output=True, text=True)
            if copy.returncode and "412" not in copy.stderr and "precondition" not in copy.stderr.lower():
                raise RuntimeError(copy.stderr)
            desc = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", uri, "--format=json"]))
            generation = str(desc["generation"])
            if int(desc["size"]) != len(data) or fetch(uri, generation) != data:
                raise ValueError("Complete generation differs: " + uri)
            records[name] = dict(archive_url=URL, archive_sha256=ARCHIVE_SHA, archive_member=item,
                                 uri=uri, generation=generation, bytes=len(data), sha256=digest,
                                 crc32c=desc.get("crc32c_hash", desc.get("crc32c")), full_generation_readback=True)
    with manifest.open("x") as stream:
        json.dump(dict(release="1.5.3", objects=records), stream, indent=2)
        stream.write("\n")


def restore(folder, manifest):
    records = json.loads(manifest.read_bytes())["objects"]
    if set(records) != {Path(item).name for item in MEMBERS}:
        raise ValueError("Manifest differs from the published release inventory")
    for item, digest in MEMBERS.items():
        name = Path(item).name
        record = records[name]
        if record["uri"] != PREFIX + name or record["sha256"] != digest or not str(record["generation"]).isdigit():
            raise ValueError("Wrong generation record for " + item)
        data = fetch(record["uri"], record["generation"])
        if len(data) != record["bytes"] or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Wrong data in GCS generation for " + item)
        keep(folder / name, data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["freeze", "restore"])
    p.add_argument("folder", type=Path)
    p.add_argument("manifest", type=Path)
    args = p.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    (freeze if args.action == "freeze" else restore)(args.folder, args.manifest)
