"""Aggregate only donor and cell-subclass annotations from versioned public H5ADs.

No expression measurements are requested. Store sample-level counts and the
per-donor covariates used for comparison, alongside asset/version provenance.
Usage: python atlas_counts.py collection.json NEW_DIRECTORY
"""
import csv
import functools
import hashlib
import io
import json
import sys
from pathlib import Path
from urllib.request import Request, urlopen

import h5py
import numpy as np


class RangeReader(io.RawIOBase):
    block_size = 1024 ** 2

    def __init__(self, url, size):
        super().__init__()
        self.url, self.size, self.position = url, size, 0
        self.etag = None
        self.hashes = {}

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = (0, self.position, self.size)[whence] + offset
        if self.position < 0:
            raise ValueError("Negative HDF5 byte offset")
        return self.position

    @functools.lru_cache(maxsize=64)
    def block(self, index):
        start = index * self.block_size
        end = min(start + self.block_size, self.size) - 1
        headers = {"Range": f"bytes={start}-{end}"}
        if self.etag is not None:
            headers["If-Match"] = self.etag
        with urlopen(Request(self.url, headers=headers), timeout=120) as response:
            if response.status != 206 or response.headers["Content-Range"] != f"bytes {start}-{end}/{self.size}":
                raise ValueError("Range or object size differs from the collection metadata")
            tag = response.headers["ETag"]
            if not tag or self.etag not in (None, tag):
                raise ValueError("Public asset changed during retrieval")
            self.etag = tag
            data = response.read(self.block_size + 1)
        if len(data) != end-start+1:
            raise ValueError("Incomplete HDF5 range")
        self.hashes[start] = hashlib.sha256(data).hexdigest()
        return data

    def readinto(self, out):
        view = memoryview(out).cast("B")
        done = 0
        while done < len(view) and self.position < self.size:
            block, offset = divmod(self.position, self.block_size)
            data = self.block(block)
            n = min(len(data)-offset, len(view)-done)
            view[done:done+n] = data[offset:offset+n]
            done += n
            self.position += n
        return done


def categorical(obs, name):
    g = obs[name]
    codes = g["codes"][:]
    if codes.min() < 0:
        raise ValueError("Missing categorical annotation in " + name)
    return g["categories"].asstr()[:], codes


def main():
    collection = json.loads(Path(sys.argv[1]).read_text())
    output = Path(sys.argv[2])
    output.mkdir()
    receipts = {}
    with (output / "counts-long.tsv").open("w", newline="") as stream, (output / "donors.tsv").open("w", newline="") as info:
        counts = csv.writer(stream, delimiter="\t", lineterminator="\n")
        cov = csv.writer(info, delimiter="\t", lineterminator="\n")
        counts.writerow(["cohort","sample","subclass","nuclei"])
        cov.writerow(["cohort","sample","Age","Sex","Source"])
        for dataset in collection["datasets"]:
            cohort = dataset["title"]
            if cohort not in ("RADC_Cohort","MSSM_Cohort","HBCC_Cohort"):
                continue
            asset, = [a for a in dataset["assets"] if a["filetype"] == "H5AD"]
            reader = RangeReader(asset["url"], asset["filesize"])
            with h5py.File(reader, "r") as h:
                obs = h["obs"]
                donor, d = categorical(obs, "donor_id")
                subtype, c = categorical(obs, "subclass")
                sex, sx = categorical(obs, "sex")
                bank, source = categorical(obs, "Source")
                age = obs["Age"][:]
                primary = obs["is_primary_data"][:]
                if len(primary) != dataset["cell_count"] or not primary.any():
                    raise ValueError("Unexpected cell count or primary-data flag")
                n = np.bincount(d[primary].astype("int64") * len(subtype) + c[primary], minlength=len(donor)*len(subtype))
                n = n.reshape(len(donor), len(subtype))
                # Group once to avoid repeatedly scanning millions of cells per donor.
                ix = np.flatnonzero(primary)
                order = ix[np.argsort(d[ix], kind="stable")]
                for group in np.split(order, np.flatnonzero(np.diff(d[order])) + 1):
                    j = d[group[0]]
                    a, s, b = (np.unique(z[group]) for z in (age, sx, source))
                    if any(len(v) != 1 for v in (a,s,b)):
                        raise ValueError("Inconsistent donor covariates: "+donor[j])
                    cov.writerow([cohort,donor[j],a[0],sex[s[0]],bank[b[0]]])
                    for label, count in zip(subtype,n[j]):
                        counts.writerow([cohort,donor[j],label,int(count)])
                receipts[cohort] = dict(url=asset["url"],dataset_version=dataset["dataset_version_id"],
                    bytes=reader.size,etag=reader.etag,observation_rows=len(primary),primary_cells=int(primary.sum()),
                    sha256_by_range_start=reader.hashes,range_bytes=reader.block_size)
            reader.block.cache_clear()
    if len(receipts) != 3:
        raise ValueError("Expected the three named brain-bank cohorts")
    (output / "assets.json").write_text(json.dumps(receipts, indent=2)+"\n")


if __name__ == "__main__":
    main()
