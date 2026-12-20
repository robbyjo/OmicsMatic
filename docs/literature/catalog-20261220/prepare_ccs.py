# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the CCS Revio comparison from a pinned NIST human HG002 BAM prefix.

Source: National Institute of Standards and Technology, GIAB HG002 Revio.
https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/README_HG002-PacBio-Revio.md
Changed 2026-12-20 for OmicsMatic. Keep the original header and first 128 complete
reads and recompress with bgzip. This subset is not an official NIST release.
No NIST endorsement is implied.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess
import zlib


PREFIX_DIGEST = "5fc1e82d0f70e2fa88bb21bc4f31b2b4e5e8fc9360bdc546a907b0d02a66b694"
UNCOMPRESSED_DIGEST = "2e2d8b22505cc93da0d0ac82a55e1aa284bcc24bec7096c43766e710a4d326e2"


def subset(prefix):
    if len(prefix) != 8 * 1024**2 or hashlib.sha256(prefix).hexdigest() != PREFIX_DIGEST:
        raise ValueError("Expected bytes 0 through 8388607 of the specified NIST HG002 Revio movie.")
    raw = bytearray()
    offset = 0
    while offset + 18 <= len(prefix):
        size = 1 + int.from_bytes(prefix[offset + 16:offset + 18], "little")
        if offset + size > len(prefix):
            break
        raw.extend(zlib.decompress(prefix[offset:offset + size], 31))
        offset += size

    def integer(start):
        return int.from_bytes(raw[start:start + 4], "little")

    end = 8 + integer(4)
    if raw[:4] != b"BAM\1" or integer(end) != 0:
        raise ValueError("Expected an unaligned BAM with an empty reference dictionary.")
    end += 4
    for _ in range(128):
        end += 4 + integer(end)
    if end > len(raw) or hashlib.sha256(raw[:end]).hexdigest() != UNCOMPRESSED_DIGEST:
        raise ValueError("Unexpected BAM header or records.")
    return raw[:end]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.prefix.open("rb") as f:
        data = subset(f.read(8 * 1024**2 + 1))
    compressed = subprocess.check_output(["bgzip", "-c"], input=data, timeout=60)
    with args.output.open("xb") as f:
        f.write(compressed)
    print(__doc__)
    print("BAM SHA-256", hashlib.sha256(compressed).hexdigest())


if __name__ == "__main__":
    main()
