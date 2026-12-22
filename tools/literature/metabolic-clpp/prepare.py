#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Fetch or verify the exact public R042 files. Only missing files are downloaded."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys
import time
from urllib.error import URLError
from urllib.request import Request, urlopen


MANIFEST = Path(__file__).with_name("sources.tsv")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(url, path, size, digest):
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    check(not part.is_symlink(), f"Unexpected link at {part}")
    failures = 0
    with part.open("ab") as f:
        while f.tell() < size:
            start = f.tell()
            # EBI supports resuming in chunks. Request an open range on Zenodo.
            end = min(size - 1, start + 16777215) if "ftp.ebi.ac.uk" in url else size - 1
            headers = {"Range": f"bytes={start}-{end}"} if start or end < size - 1 else {}
            try:
                with urlopen(Request(url, headers=headers), timeout=120) as source:
                    if source.status == 206:
                        expected = f"bytes {start}-{end}/{size}"
                        check(source.getheader("Content-Range") == expected, f"Range changed for {path.name}")
                    else:
                        check(source.status == 200 and not start, f"Source cannot resume {path.name}")
                        end = size - 1
                    while f.tell() <= end:
                        block = source.read(min(1048576, end + 1 - f.tell()))
                        if not block:
                            break
                        f.write(block)
            except (URLError, TimeoutError, ConnectionError) as exc:
                print("WARNING", path.name, exc, file=sys.stderr)
            if f.tell() == start:
                failures += 1
                if failures >= 4:
                    raise URLError(f"No progress on {path.name}. Retry to resume.")
                time.sleep(3 * failures)
            else:
                failures = 0
    check(part.stat().st_size == size and sha(part) == digest,
          f"Bad transfer. Review and remove the incomplete file {part} before retrying.")
    check(not path.exists(), f"Destination appeared during transfer: {path}")
    part.rename(path)


def verify(root, download=False):
    with MANIFEST.open(encoding="utf-8") as f:
        entries = list(csv.DictReader(f, delimiter="\t"))
    check(len(entries) == len({x["file"] for x in entries}) == 28, "Expected 28 different files")
    for entry in entries:
        path = root / entry["file"]
        check(path.resolve().is_relative_to(root.resolve()), "File outside the source directory")
        size = int(entry["bytes"])
        if not path.exists() and download:
            print("Fetching", path.name, flush=True)
            fetch(entry["url"], path, size, entry["sha256"])
        check(path.stat().st_size == size and sha(path) == entry["sha256"],
              f"Content differs at {path}. Keep your original and use a new directory.")
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", required=True, type=Path)
    parser.add_argument("--download", action="store_true", help="Retrieve missing public files")
    args = parser.parse_args()
    try:
        entries = verify(args.sources, args.download)
        print("Verified", len(entries), "files totalling", sum(int(x["bytes"]) for x in entries), "bytes")
    except (FileNotFoundError, URLError, TimeoutError) as exc:
        print("SKIP3", exc, "Supply the files or retry with --download and network access.", file=sys.stderr)
        return 3
    except (ValueError, OSError) as exc:
        print("FAIL2", exc, "Review the source directory before retrying.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
