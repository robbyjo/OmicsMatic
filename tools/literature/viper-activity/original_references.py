"""Restore or freeze the independent GPL human bcellViper data release."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

RELEASE = "1.48.0"
COMMIT = "a214acd4c55a063351c2b1b232101ac494339714"
URL = f"https://raw.githubusercontent.com/bioc/bcellViper/{COMMIT}/data/bcellViper.rda"
URI = "gs://fhs-data/joehanes/omicsmatic/references/viper-activity/bcellViper-1.48.0/dbf484e65770ed66/bcellViper.rda"
SIZE = 11674608
SHA = "dbf484e65770ed662c08c31c61138895fc281959b869f95f0b926bf1d9956261"


def verify(data):
    if len(data) != SIZE or hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("The B-cell data failed the pinned size or digest check")


def freeze(path, manifest):
    if path.exists():
        verify(path.read_bytes())
    else:
        with urllib.request.urlopen(URL, timeout=90) as response:
            data = response.read(SIZE + 1)
        verify(data)
        with path.open("xb") as out:
            out.write(data)
    check = subprocess.run(["gcloud", "storage", "objects", "describe", URI, "--format=json"],
                           capture_output=True, text=True)
    if check.returncode:
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), URI], check=True)
    info = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", URI, "--format=json"]))
    if int(info["size"]) != SIZE:
        raise ValueError("Unexpected remote object size")
    gen = str(info["generation"])
    location = f"{URI}#{gen}"
    verify(subprocess.check_output(["gcloud", "storage", "cat", location]))
    report = dict(source=URL, source_commit=COMMIT, release=RELEASE, license="GPL (>=2)",
                  uri=URI, generation=gen, bytes=SIZE, sha256=SHA, full_generation_readback=True,
                  crc32c=info.get("crc32c_hash", info.get("crc32c")), restore=["gcloud", "storage", "cp", location, path.name])
    with manifest.open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")


def restore(path, manifest):
    report = json.loads(manifest.read_bytes())
    if report["uri"] != URI or report["sha256"] != SHA or not report["full_generation_readback"]:
        raise ValueError("Unexpected reference manifest")
    data = subprocess.check_output(["gcloud", "storage", "cat", URI + "#" + str(report["generation"])])
    verify(data)
    with path.open("xb") as stream:
        stream.write(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["freeze", "restore"])
    parser.add_argument("file", type=Path)
    parser.add_argument("manifest", type=Path)
    a = parser.parse_args()
    (freeze if a.mode == "freeze" else restore)(a.file, a.manifest)
