#!/usr/bin/env python3
"""Select the unmodified R015 hippocampus CIS model from the public Rossi et al. deposit."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import hashlib
import io
import json
from pathlib import Path
import sys
from urllib.request import Request, urlopen
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

RECORD = "https://zenodo.org/api/records/18936827"
ARCHIVE = RECORD + "/files/Data.zip/content"
SIZE = 4_067_297_202
MD5 = "md5:48f3d3710b0e81872a91db595b84fb54"  # Depositor metadata only. Never download Data.zip in full.
MEMBER = "Data/predictive_models/CIS/CIS_HP.db"
SHA256 = "c413baf116c62c90b0f025fba8f5fb0949e038900bac90ff34929d67d1a578e5"
START, STOP = 1_845_239_170, 1_848_653_572  # ZIP local header through data descriptor, stop exclusive.
DIRECTORY = SIZE - 5080 - 22  # Central directory and end record, no compressed contents.
TITLE = ("Co-expression-based models improve eQTL predictions for transcriptome-wide association "
         "studies and highlight new schizophrenia-associated genes")


def require(condition, problem):
    if not condition:
        raise ValueError(problem)


def fetch(start=None, stop=None):
    headers = {"Accept-Encoding": "identity", "User-Agent": "OmicsMatic/0.4 (public model selection)"}
    if start is None:
        url, limit = RECORD, 1_048_576
    else:
        require((start, stop) in ((DIRECTORY, SIZE), (START, STOP)), "Unexpected archive interval")
        url, limit = ARCHIVE, stop - start
        headers["Range"] = f"bytes={start}-{stop - 1}"
    with urlopen(Request(url, headers=headers), timeout=90) as response:
        require(response.headers.get("Content-Encoding", "identity") == "identity", "Unexpected encoding")
        if start is not None:
            # Reject servers ignoring Range before reading any response body.
            require(response.status == 206 and response.headers.get("Content-Range") ==
                    f"bytes {start}-{stop - 1}/{SIZE}", "Zenodo did not honor the exact byte range")
        data = response.read(limit + 1)
        require(len(data) <= limit and (start is None or len(data) == limit), "Unexpected response length")
        return data


class SelectedRanges(io.RawIOBase):
    """Present the ZIP directory and one local member at their original offsets, entirely in memory."""

    def __init__(self, directory):
        self.ranges = {DIRECTORY: directory}
        self.position = 0

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = (0, self.position, SIZE)[whence] + offset
        require(0 <= self.position <= SIZE, "Invalid ZIP offset")
        return self.position

    def read(self, size=-1):
        end = SIZE if size < 0 else min(self.position + size, SIZE)
        for start, data in self.ranges.items():
            if start <= self.position <= end <= start + len(data):
                data = data[self.position - start:end - start]
                self.position = end
                return data
        raise ValueError("Unexpected ZIP read outside the selected member and directory")


def select():
    record = json.loads(fetch())
    meta = record["metadata"]
    require(record["doi"] == "10.5281/zenodo.18936827" and meta["title"] == TITLE and
            meta["version"] == "v1.0" and meta["license"]["id"] == "mit-license",
            "Unexpected Zenodo study identity, version or license")
    archive, = (entry for entry in record["files"] if entry["key"] == "Data.zip")
    require(archive["size"] == SIZE and archive["checksum"] == MD5 and archive["links"]["self"] == ARCHIVE,
            "Zenodo archive metadata differs from the reviewed deposit")
    directory = fetch(DIRECTORY, SIZE)
    stream = SelectedRanges(directory)
    with ZipFile(stream) as zipped:
        info, = (i for i in zipped.infolist() if i.filename == MEMBER)
        require(info.header_offset == START and info.compress_type == ZIP_DEFLATED and
                info.compress_size == 3_414_288 and info.file_size == 9_527_296 and info.CRC == 0x9F6ACE77,
                "Unexpected CIS_HP.db directory entry")
        block = fetch(START, STOP)
        require(hashlib.sha256(block).hexdigest() ==
                "f881a05c7347ae6556e21b19156b6324e50b673a869247f819f5f67aa5128db0",
                "Changed local ZIP record")
        stream.ranges[START] = block
        model = zipped.read(info)  # Checks the local member name and decompressed CRC32.
    require(len(model) == info.file_size and hashlib.sha256(model).hexdigest() == SHA256,
            "CIS_HP.db does not match the reviewed model")
    receipt = {
        "study": "https://doi.org/10.1038/s41588-026-02646-3",
        "deposit": "https://doi.org/" + record["doi"], "record_api": RECORD,
        "version": meta["version"], "license_id": meta["license"]["id"],
        "archive": ARCHIVE, "archive_bytes": SIZE, "archive_checksum_as_reported": MD5,
        "directory_range_inclusive": [DIRECTORY, SIZE - 1], "directory_sha256": hashlib.sha256(directory).hexdigest(),
        "member": MEMBER, "zip_record_range_inclusive": [START, STOP - 1],
        "zip_record_sha256": hashlib.sha256(block).hexdigest(), "compressed_bytes": info.compress_size,
        "crc32": f"{info.CRC:08x}", "bytes": len(model), "sha256": SHA256,
    }
    return model, receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Directory for R015.db and R015-source.json")
    folder = parser.parse_args().out
    model, receipt = folder / "R015.db", folder / "R015-source.json"
    try:
        require(not any(p.exists() or p.is_symlink() for p in (model, receipt)), "Use fresh output names")
        data, source = select()
        folder.mkdir(parents=True, exist_ok=True)
        with model.open("xb") as out:
            out.write(data)
        with receipt.open("x", encoding="utf-8", newline="\n") as out:
            json.dump(source, out, indent=2)
            out.write("\n")
    except (OSError, ValueError, KeyError, BadZipFile) as exc:
        print(f"ERROR: {exc}. Check Zenodo access, release metadata and output paths. "
              "Skip analysis until both files are verified.", file=sys.stderr)
        return 2
    print(f"Verified {MEMBER} SHA-256 {SHA256}")
    print("WARNING: The original model uses refAllele and effectAllele. "
          "Use a reader that supports this schema before scoring.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
