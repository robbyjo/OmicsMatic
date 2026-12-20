#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Acquire or verify human MSFragger controls from doi:10.5281/zenodo.21902795.

Use Python 3.11+ with --out NEW_DIR for the six pinned ZIP members. Use
--verify EXISTING_DIR to check the same six files without network access.
These are independent controls. No licensed search or study replay is run.
"""
import argparse
import hashlib
import http.client
import struct
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path, PurePosixPath
from typing import NamedTuple


URL = "https://zenodo.org/api/records/21902795/files/{}/content"
TAIL = 65536
CHUNK = 8 * 1024 * 1024
ARCHIVES = {
    "HeLa.zip": (1068574159, "7d5b131ae1b1e311c1df231ac5d205392dca026c7072cd18aee49674e71f5d20"),
    "Histone.zip": (1539902754, "dab83edc5fbb41e820bd3f2df90b1101d2aa416492fdbeb4f448f6d46f8ebd11"),
}
STEM = "20171001_QE3_nLC7_DBJ_SA_LFQphos_LCMS_Rep_01"
FRAGPIPE = "HeLa/Fragpipe_results/HeLa_rep_1/"


class Member(NamedTuple):
    name: str
    offset: int
    compressed: int
    expanded: int
    crc: int
    sha256: str

    @property
    def basename(self):
        return PurePosixPath(self.name).name


MEMBERS = {
    "HeLa.zip": (
        Member("HeLa/mzml_files/" + STEM + ".mzML", 17073113, 61932060, 177795965, 0xa40bf793,
               "200a0a14059259b4e32b8b8ede9bd32fbb37cc845fde2591f5be37c09e54e95d"),
        Member("HeLa/MSFragger_results/" + STEM + ".tsv", 529151970, 27384072, 82400446, 0xba5a74a7,
               "11c3fb6221b2eb1dce61e3dc939668010cf9eb72a3ecc3e89b7165596884c8b8"),
        Member(FRAGPIPE + STEM + ".pepXML", 665978696, 5862122, 32911968, 0x737266ee,
               "e1399d1958cb4cafc9ffb46639698167a9e39489850641b2ee0e0054c28c6b7a"),
        Member(FRAGPIPE + STEM + ".pin", 671840980, 1205122, 4014737, 0x60d2e866,
               "f33989ac12688ec98a246c211e609f305cc7e049014ddccf3c70b518754cbb90"),
        Member(FRAGPIPE + "fragger.params", 726128862, 3739, 10365, 0xc6d67267,
               "7e36825bee92fe99999d4189c2c3c2629e10cccb12213c366f27f1d0600216f6"),
    ),
    "Histone.zip": (
        Member("Histone/MSFragger_results/F140814_Sample3_Frozen_H3_01.tsv", 762116254, 2683722, 11311527,
               0xeb211955, "1287d5f4a45b1edb22cffd63b994ccf43650ad3c281b437769a5c68c554cf90e"),
    ),
}


class Integrity(Exception):
    """The pinned version could not be confirmed."""


class Unavailable(Exception):
    """The source or local inputs are unavailable."""


def check(condition, context):
    if not condition:
        raise Integrity(context)


def read_range(archive, offset, size):
    total = ARCHIVES[archive][0]
    end = offset + size - 1
    check(0 <= offset <= end < total and size <= CHUNK, "Invalid byte range")
    headers = {"Range": f"bytes={offset}-{end}", "Accept-Encoding": "identity",
               "User-Agent": "OmicsMatic-human-PSM-control/1"}
    for attempt in range(4):
        try:
            request = urllib.request.Request(URL.format(archive), headers=headers)
            with urllib.request.urlopen(request, timeout=120) as reply:
                if reply.status == 200:
                    raise Unavailable("The server did not honor the range request")
                check(reply.status == 206 and reply.headers.get("Content-Range") == f"bytes {offset}-{end}/{total}",
                      f"Unexpected range or archive size for {archive}")
                body = reply.read(size + 1)
                check(len(body) == size, f"Incorrect response length in {archive}")
                return body
        except (OSError, http.client.HTTPException) as exc:
            if attempt == 3:
                raise Unavailable(f"Cannot retrieve bytes {offset}-{end} of {archive}") from exc
            time.sleep(2 ** attempt)


def directory(archive):
    """Verify the pinned ZIP32 directory, including exact extents of selected members."""
    total, expected = ARCHIVES[archive]
    tail = read_range(archive, total - TAIL, TAIL)
    check(hashlib.sha256(tail).hexdigest() == expected, f"Directory hash mismatch in {archive}")
    signature, disk, source, count, records, size, start, comment = struct.unpack("<4s4H2LH", tail[-22:])
    check(signature == b"PK\x05\x06" and disk == source == comment == 0 and count == records
          and start + size == total - 22 and size <= TAIL - 22, "Unexpected ZIP end record")
    pos = TAIL - 22 - size
    entries = {}
    for _ in range(count):
        fields = struct.unpack_from("<4s6H3L5H2L", tail, pos)
        length, extra, note = fields[10:13]
        name = tail[pos + 46:pos + 46 + length]
        pos += 46 + length + extra + note
        check(fields[0] == b"PK\x01\x02" and fields[13] == 0 and pos <= TAIL - 22 and name not in entries,
              "Invalid or duplicate ZIP directory entry")
        entries[name] = fields
    check(pos == TAIL - 22, "ZIP directory boundary changed")
    offsets = sorted(v[-1] for v in entries.values()) + [start]
    check(len(set(offsets)) == count + 1 and offsets[-1] == start, "Bad ZIP local offsets")
    for item in MEMBERS[archive]:
        fields = entries.get(item.name.encode("ascii"))
        check(fields is not None and fields[3:5] == (8, 8) and fields[-1] == item.offset
              and fields[7:10] == (item.crc, item.compressed, item.expanded),
              f"Central directory mismatch for {item.basename}")
        end = item.offset + 30 + len(item.name) + 32 + item.compressed + 16
        check(end == offsets[offsets.index(item.offset) + 1], f"ZIP member boundary changed for {item.basename}")


def extract(archive, item, out):
    """The selected members use raw DEFLATE, a 32-byte local extra and a signed data descriptor."""
    header_size = 30 + len(item.name) + 32
    length = header_size + item.compressed + 16
    decoder = zlib.decompressobj(-15)
    digest = hashlib.sha256()
    crc = 0
    with (out / item.basename).open("xb") as dest:
        # Keep the last 16 bytes together even at a chunk boundary.
        offset = 0
        while offset < length:
            remaining = length - offset
            take = remaining if remaining <= CHUNK else min(CHUNK, remaining - 16)
            chunk = read_range(archive, item.offset + offset, take)
            if offset == 0:
                head = struct.unpack_from("<4s5H3L2H", chunk)
                check(head[0] == b"PK\x03\x04" and head[2:4] == (8, 8) and head[6:9] == (0, 0, 0)
                      and head[9:] == (len(item.name), 32) and chunk[30:30 + len(item.name)] == item.name.encode("ascii"),
                      f"Unexpected local header for {item.basename}")
                chunk = chunk[header_size:]
            offset += take
            if offset == length:
                check(struct.unpack("<4s3L", chunk[-16:]) == (b"PK\x07\x08", item.crc, item.compressed, item.expanded),
                      f"Bad ZIP data descriptor for {item.basename}")
                chunk = chunk[:-16]
            expanded = decoder.decompress(chunk, item.expanded - dest.tell() + 1)
            check(not decoder.unconsumed_tail and not decoder.unused_data and dest.tell() + len(expanded) <= item.expanded,
                  f"Incorrect DEFLATE length for {item.basename}")
            dest.write(expanded)
            digest.update(expanded)
            crc = zlib.crc32(expanded, crc)
        check(decoder.eof and dest.tell() == item.expanded and crc == item.crc and digest.hexdigest() == item.sha256,
              f"Size, CRC32 or SHA-256 mismatch for {item.basename}")


def verify(folder):
    for group in MEMBERS.values():
        for item in group:
            path = folder / item.basename
            if not path.is_file():
                raise Unavailable(f"Missing {item.basename}")
            check(not path.is_symlink() and path.stat().st_size == item.expanded, f"Unexpected file {item.basename}")
            with path.open("rb") as stream:
                check(hashlib.file_digest(stream, "sha256").hexdigest() == item.sha256,
                      f"Incorrect SHA-256 for {item.basename}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path, help="Fetch into a new directory")
    group.add_argument("--verify", type=Path, help="Check local files offline")
    args = parser.parse_args()
    try:
        if args.verify is not None:
            verify(args.verify)
        else:
            path = args.out
            check(not path.exists() and not path.is_symlink() and path.parent.is_dir(),
                  "Choose a new output directory under an existing writable parent")
            with tempfile.TemporaryDirectory(prefix=".human-controls-", dir=path.parent) as tmp:
                staging = Path(tmp)
                for archive, group in MEMBERS.items():
                    directory(archive)
                    for item in group:
                        print(f"Reading {item.basename}", flush=True)
                        extract(archive, item, staging)
                verify(staging)
                check(not path.exists() and not path.is_symlink(), "Destination appeared during download")
                staging.rename(path)
    except Unavailable as exc:
        print("SKIP3.", exc, "Restore access or the six pinned files and retry. Skip the comparison meanwhile.",
              file=sys.stderr)
        return 3
    except (Integrity, struct.error, zlib.error) as exc:
        print("FAIL2.", exc, "Verify the exact Zenodo version and file integrity before use.", file=sys.stderr)
        return 2
    except OSError:
        print("FAIL2. Check local permissions, disk space and destination. Do not use partial files.", file=sys.stderr)
        return 2
    print("PASS. All six independent human controls match their pinned SHA-256 values.")
    print("WARNING. No licensed search was run. The stand-alone TSV and FragPipe outputs can differ.",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
