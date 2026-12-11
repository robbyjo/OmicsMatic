"""Recover the eleven human DeStruct reference files from the original public Mondrian archive."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile
import tempfile
import urllib.request


class DigestReader:
    def __init__(self, stream):
        self.stream = stream
        self.digest = hashlib.sha256()
        self.size = 0

    def read(self, size):
        block = self.stream.read(size)
        self.digest.update(block)
        self.size += len(block)
        return block


def restore(receipt, destination):
    metadata = json.loads(receipt.read_text(encoding="utf-8"))
    members = {row["member"]: row for row in metadata["files"]}
    destination = destination.absolute()
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=".destruct-reference-", dir=destination.parent))
    try:
        request = urllib.request.Request(metadata["url"], headers={"If-Match": metadata["etag"]})
        with urllib.request.urlopen(request, timeout=180) as response:
            source = DigestReader(response)
            with tarfile.open(fileobj=source, mode="r|gz") as control:
                for entry in control:
                    if entry.name not in members:
                        continue
                    row = members[entry.name]
                    if not entry.isfile() or Path(row["name"]).name != row["name"] or entry.size != row["bytes"]:
                        raise ValueError(f"Unexpected source member {entry.name}")
                    target = temporary / row["name"]
                    with control.extractfile(entry) as incoming, target.open("xb") as output:
                        content = DigestReader(incoming)
                        shutil.copyfileobj(content, output, 1024 * 1024)
                    if content.digest.hexdigest() != row["sha256"] or content.size != row["bytes"]:
                        raise ValueError(f"Source member changed: {entry.name}")
            while source.read(1024 * 1024):
                pass
        if source.size != metadata["archive_bytes"] or source.digest.hexdigest() != metadata["archive_sha256"]:
            raise ValueError("The original Mondrian archive changed")
        if {path.name for path in temporary.iterdir()} != {row["name"] for row in members.values()}:
            raise ValueError("The source archive is missing a required member")
        if destination.exists():
            raise FileExistsError(destination)
        os.rename(temporary, destination)
    finally:
        if temporary.exists():
            shutil.rmtree(temporary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("new_reference_directory", type=Path)
    args = parser.parse_args()
    restore(args.receipt, args.new_reference_directory)
