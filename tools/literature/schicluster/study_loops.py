#!/usr/bin/env python3
"""Read and verify only the four P053 cluster-loop tables inside the supplement."""

import argparse
import collections
import csv
import hashlib
import io
import json
from pathlib import Path
import urllib.request
import zipfile
import zlib

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10719095.1/41586_2023_6819_MOESM3_ESM.zip"
SIZE = 869923769
# Uncompressed member digests and species labels from the deposited table identifiers.
PINS = {
    22: ("human", "31a7c43e64cce1cb56698850d8a3b32f5a18ac64de54b59c52c0a909914ee1fd"),
    23: ("macaque", "7e8f43ad6f7d9db2b00dea115cc27b0934915eca13eb37b819b4e58d43ba128f"),
    24: ("marmoset", "a548aa7bb8c6c9dd3559a49ea9330cf178c97be2476096ab96082cc62c26e23c"),
    25: ("mouse", "3d935947c2a70b1d5266b8d0b4c2a1d6e7548edd04b8717d1540a6e7b76ebb45"),
}


class RangeReader(io.RawIOBase):
    """Seekable read-only ZIP with bounded byte ranges from a fixed HTTP object."""

    def __init__(self):
        self.position = 0

    def seekable(self):
        return True

    def seek(self, offset, whence=0):
        base = [0, self.position, SIZE][whence]
        if not 0 <= base + offset <= SIZE:
            raise ValueError("Seek outside published ZIP")
        self.position = base + offset
        return self.position

    def tell(self):
        return self.position

    def read(self, length=-1):
        remaining = SIZE - self.position
        count = remaining if length < 0 else min(remaining, length)
        if not count:
            return b""
        if count > 10 << 20:
            raise ValueError("Refusing an unexpectedly large member read")
        last = self.position + count - 1
        req = urllib.request.Request(URL, headers={"Range": f"bytes={self.position}-{last}"})
        with urllib.request.urlopen(req, timeout=90) as r:
            if r.status != 206 or r.headers["Content-Range"] != f"bytes {self.position}-{last}/{SIZE}":
                raise IOError("Server did not return the exact requested range")
            blob = r.read()
        if len(blob) != count:
            raise IOError("Truncated range")
        self.position += count
        return blob


def summarize():
    results = []
    with zipfile.ZipFile(RangeReader()) as archive:
        for table, (species, sha) in PINS.items():
            name = f"Supplementary Tables 1-34/Supplementary_Table_{table}.tsv"
            meta = archive.getinfo(name)
            content = archive.read(meta)
            if hashlib.sha256(content).hexdigest() != sha or zlib.crc32(content) != meta.CRC:
                raise ValueError(f"Published member changed: {name}")
            counts = collections.Counter()
            ids = set()
            rows = 0
            with io.TextIOWrapper(io.BytesIO(content), encoding="utf-8-sig") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    if not row["loop_id"].startswith(species + "_union_"):
                        raise ValueError(f"Unexpected species or loop ID in {name}")
                    rows += 1
                    ids.add(row["loop_id"])
                    labels = [x.strip() for x in row["celltype"].split(",")]
                    if any(not label for label in labels) or len(set(labels)) != len(labels):
                        raise ValueError(f"Invalid cell-type annotation in {name}")
                    counts.update(labels)
            results.append(
                {
                    "table": table,
                    "species": species,
                    "member": name,
                    "compressed_bytes": meta.compress_size,
                    "uncompressed_bytes": meta.file_size,
                    "crc32": f"{meta.CRC:08x}",
                    "sha256": sha,
                    "data_rows": rows,
                    "unique_loop_ids": len(ids),
                    "per_cell_type_rows": dict(sorted(counts.items())),
                    "columns": reader.fieldnames,
                }
            )
    return {
        "schema_version": 1,
        "paper": "P053",
        "source_url": URL,
        "archive_bytes": SIZE,
        "scope": "Author-reported species union loops. A loop can carry multiple cell-type annotations.",
        "tables": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(json.dumps(summarize(), indent=2) + "\n")
