# SPDX-License-Identifier: GPL-3.0-or-later
"""Rebuild a four-column comparison fixture from the public R046 H5AD using byte ranges."""
import argparse
import hashlib
import io
import json
import time
import urllib.request
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RECORD = ROOT / "docs/literature/matplotlib/R046-sample-counts.json"
URL = "https://datasets.cellxgene.cziscience.com/653a6331-6de4-4f39-b32d-6c528288e897.h5ad"


class Remote(io.RawIOBase):
    block = 256 * 1024

    def __init__(self, record):
        super().__init__()
        self.offset = 0
        self.pages = {}
        self.size = record["remote_bytes"]
        self.etag = record["etag"]
        if record["url"] != URL:
            raise ValueError("Unexpected atlas source")

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.offset

    def seek(self, offset, whence=0):
        value = [0, self.offset, self.size][whence] + offset
        if value < 0:
            raise ValueError("Negative position")
        self.offset = value
        return value

    def page(self, start):
        if start not in self.pages:
            if len(self.pages) >= 512:
                raise IOError("Exceeded the range request budget. Check the published object version.")
            end = min(self.size, start + self.block) - 1
            request = urllib.request.Request(URL, headers={
                "Range": f"bytes={start}-{end}", "Accept-Encoding": "identity", "If-Match": self.etag})
            for attempt in range(3):
                try:
                    with urllib.request.urlopen(request, timeout=60) as response:
                        if (response.status != 206 or response.getheader("ETag") != self.etag
                                or response.getheader("Content-Range") != f"bytes {start}-{end}/{self.size}"):
                            raise ValueError("Server did not return the expected H5AD byte range and version")
                        data = response.read(self.block + 1)
                        if len(data) != end - start + 1:
                            raise IOError("Truncated response")
                        self.pages[start] = data
                    break
                except OSError:
                    if attempt == 2:
                        raise
                    time.sleep(2 ** attempt)
        return self.pages[start]

    def readinto(self, buffer):
        view = memoryview(buffer).cast("B")
        count = 0
        while count < len(view) and self.offset < self.size:
            within = self.offset % self.block
            data = self.page(self.offset - within)
            n = min(len(data) - within, len(view) - count)
            view[count:count + n] = data[within:within + n]
            count += n
            self.offset += n
        return count


def extract(out):
    record = json.loads(RECORD.read_text(encoding="utf8"))
    fields = {}
    with Remote(record) as source, h5py.File(source, "r") as atlas:
        for key, expected in record["columns"].items():
            data = atlas["obs"][key]
            codes = data["codes"][:]
            categories = data["categories"].asstr()[:].tolist()
            if (codes.shape != (record["total_cells"],) or str(codes.dtype) != expected["codes_dtype"]
                    or hashlib.sha256(codes.tobytes()).hexdigest() != expected["codes_sha256"]
                    or hashlib.sha256(json.dumps(categories, ensure_ascii=False).encode()).hexdigest()
                    != expected["categories_sha256"]):
                raise ValueError("Published data changed for " + key)
            fields[key] = (codes, categories)
        print(len(source.pages), "range blocks,", sum(map(len, source.pages.values())), "bytes")
    with h5py.File(out, "x") as fixture:
        for key, (codes, categories) in fields.items():
            group = fixture.create_group("obs/" + key)
            group.attrs["encoding-type"] = "categorical"
            group.attrs["encoding-version"] = "0.2.0"
            group.attrs["ordered"] = False
            group.create_dataset("codes", data=codes, compression="gzip")
            group.create_dataset("categories", data=np.array(categories, dtype=h5py.string_dtype()))
    print("Verified all four categorical fields for", record["total_cells"], "cells")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    extract(parser.parse_args().out)
