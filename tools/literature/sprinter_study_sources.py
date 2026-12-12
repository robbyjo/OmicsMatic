#!/usr/bin/env python3
"""Fetch the P079 public source tables, verifying each exact ZIP member or Zenodo file."""
import argparse
import binascii
import hashlib
import io
import json
import os
import struct
import time
import urllib.request
import zipfile
import zlib
from pathlib import Path


RECORD = "13754279"
ZIP = "sprinter_data.zip"
TABLES = {
    "GT": [ploidy + "_" + table for ploidy in ("diploid", "tetraploid") for table in
           ("sprinter_inf", "identification_exp", "prolif_exp")] + ["tetraploid_cloneassign_exp"],
    "NSCLC": ["sprinter_inf", "sprinter_sfractions_bootstrap", "sprinter_test_clones",
              "cntable_cells", "cntable_clones", "nuclear_diameter_clones_min", "nuclear_diameter_clones_decile"],
    "TNBC_HGSC": ["sprinter_inf", "sprinter_inf_selected", "sprinter_bootstrap", "G2overS_HRD_analysis"],
}


def fetch(url, start=None, end=None):
    for attempt in range(4):
        headers = {"User-Agent": "OmicsMatic study-source verification"}
        if start is not None:
            headers["Range"] = f"bytes={start}-{end}"
        request = urllib.request.Request(url, headers=headers)
        try:
            response = urllib.request.urlopen(request, timeout=120)
            if start is not None:
                expected = f"bytes {start}-{end}/"
                if response.status != 206 or not response.headers.get("Content-Range", "").startswith(expected):
                    response.close()
                    raise ValueError("Server did not honor the exact ZIP range")
            return response
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


class Tail(io.BytesIO):
    """Read the ZIP central directory in its original file-coordinate system."""
    def __init__(self, data, offset):
        self.offset = offset
        super().__init__(data)

    def seek(self, pos, whence=0):
        return super().seek(pos - self.offset if whence == 0 else pos, whence) + self.offset

    def tell(self):
        return super().tell() + self.offset


def hashes(path):
    sha, md5, crc = hashlib.sha256(), hashlib.md5(), 0
    with path.open("rb") as src:
        for block in iter(lambda: src.read(1 << 20), b""):
            sha.update(block)
            md5.update(block)
            crc = binascii.crc32(block, crc)
    return dict(bytes=path.stat().st_size, sha256=sha.hexdigest(), md5=md5.hexdigest(), crc32=f"{crc:08x}")


def write_stream(response, destination, decoder=None):
    with response as src:
        out = destination.open("xb")
        try:
            with out:
                for block in iter(lambda: src.read(1 << 20), b""):
                    out.write(decoder.decompress(block) if decoder else block)
                if decoder:
                    out.write(decoder.flush())
                    if not decoder.eof:
                        raise ValueError("Truncated compressed ZIP member")
        except Exception:
            destination.unlink()
            raise


def get_record(record):
    with fetch(f"https://zenodo.org/api/records/{record}") as response:
        return {f["key"]: f for f in json.load(response)["files"]}


def verify_and_publish(part, target, size, checksum, algorithm):
    path = target if target.exists() else part
    info = hashes(path)
    if info["bytes"] != size or info[algorithm] != checksum:
        raise ValueError("Source size or checksum differs for " + target.name)
    if path == part:
        os.rename(part, target)
    return info


def prepare(out, demos):
    out.mkdir(parents=True, exist_ok=True)
    record = get_record(RECORD)[ZIP]
    size, base = record["size"], record["links"]["self"]
    if size != 12622710313 or record["checksum"] != "md5:8f1d1f396693162491f7071445f25da1":
        raise ValueError("Zenodo archive metadata changed")
    start = size - (1 << 16)
    with fetch(base + "?tail=65536", start, size - 1) as response:
        tail = Tail(response.read(), start)
    result = {}
    with zipfile.ZipFile(tail) as archive:
        for group, stems in TABLES.items():
            for stem in stems:
                name = f"sprinter_data/{group}/{stem}.tsv.gz"
                entry = archive.getinfo(name)
                path = out / name
                path.parent.mkdir(parents=True, exist_ok=True)
                tmp = path.with_suffix(path.suffix + ".fetching")
                if not path.exists():
                    pos = entry.header_offset
                    with fetch(base + f"?local={pos}", pos, pos + 29) as response:
                        header = response.read()
                    if header[:4] != b"PK\x03\x04":
                        raise ValueError("ZIP local header mismatch")
                    fn, extra = struct.unpack_from("<HH", header, 26)
                    begin = pos + 30 + fn + extra
                    end = begin + entry.compress_size - 1
                    if entry.compress_type not in (zipfile.ZIP_DEFLATED, zipfile.ZIP_STORED):
                        raise ValueError("Unsupported ZIP compression method")
                    decoder = zlib.decompressobj(-15) if entry.compress_type == zipfile.ZIP_DEFLATED else None
                    write_stream(fetch(base + f"?member={begin}", begin, end), tmp, decoder)
                info = verify_and_publish(tmp, path, entry.file_size, f"{entry.CRC:08x}", "crc32")
                result[name] = dict(**info, record=RECORD, archive_member=name, publisher_zip_crc32=info["crc32"])
    if demos:
        for name, item in get_record("14060548").items():
            if name not in ("gt_diploid.tsv.gz", "gt_tetraploid.tsv.gz"):
                raise ValueError("Unexpected demo file")
            path = out / name
            tmp = path.with_suffix(path.suffix + ".fetching")
            if not path.exists():
                write_stream(fetch(item["links"]["self"]), tmp)
            checksum = item["checksum"].removeprefix("md5:")
            info = verify_and_publish(tmp, path, item["size"], checksum, "md5")
            result[name] = dict(**info, record="14060548", publisher_md5=checksum)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--demo-inputs", action="store_true", help="Include the two original read-count files")
    args = parser.parse_args()
    records = prepare(args.out, args.demo_inputs)
    args.manifest.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
