"""Obtain only the public P144 calibration and MaxQuant tables used by the comparison."""
import argparse
import hashlib
import http.client
import json
from pathlib import Path
import shutil
import struct
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zlib


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def request(url, size, offset=None, total=None):
    headers = {"Accept-Encoding": "identity"}
    if offset is not None:
        headers["Range"] = f"bytes={offset}-{offset+size-1}"
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=180) as r:
                if offset is not None:
                    expect = f"bytes {offset}-{offset+size-1}/{total}"
                    if r.status != 206 or r.headers.get("Content-Range") != expect:
                        raise ValueError("Server did not serve the requested byte range")
                block = r.read(size+1)
                if len(block) != size:
                    raise ConnectionError("Truncated response")
                return block
        except (TimeoutError, urllib.error.URLError, ConnectionError, http.client.IncompleteRead):
            if attempt == 3:
                if offset is not None and size > 1024*1024:
                    middle = size // 2
                    return (request(url, middle, offset, total) +
                            request(url, size-middle, offset+middle, total))
                raise
            time.sleep(2**attempt)


def extract(folder, name, source, info):
    offset = info["offset"]
    left = 30 + len(name) + info["compressed"]
    crc = 0
    decoder = zlib.decompressobj(-15)
    with (folder / name).open("xb") as dest:
        while left:
            size = min(8*1024*1024, left)
            chunk = request(source["url"], size, offset, source["bytes"])
            if offset == info["offset"]:
                length, extra = struct.unpack_from("<HH", chunk, 26)
                if (chunk[:4] != b"PK\x03\x04" or length != len(name) or extra or
                        chunk[30:30+length] != name.encode() or struct.unpack_from("<H", chunk, 8)[0] != 8):
                    raise ValueError("Unexpected ZIP header for " + name)
                chunk = chunk[30+length:]
            decoded = decoder.decompress(chunk, info["bytes"]-dest.tell()+1)
            if dest.tell()+len(decoded) > info["bytes"] or decoder.unconsumed_tail:
                raise ValueError("Output exceeds declared size for " + name)
            dest.write(decoded)
            crc = zlib.crc32(decoded, crc)
            offset += size
            left -= size
    if not decoder.eof or decoder.unused_data or hex(crc) != info["crc32"]:
        raise ValueError("Incomplete member or CRC mismatch for " + name)


def prepare(args):
    src = json.loads(Path(__file__).with_name("sources.json").read_text())
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose a new destination")
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        folder = Path(tmp) / "inputs"
        folder.mkdir(mode=0o700)
        for name, pin in src["files"].items():
            path = folder / name
            if args.local:
                shutil.copyfile(args.local / name, path)
            elif "offset" in pin:
                extract(folder, name, src["archive"], pin)
            else:
                path.write_bytes(request(pin["url"], pin["bytes"]))
            if path.stat().st_size != pin["bytes"] or sha(path) != pin["sha256"]:
                raise ValueError("Wrong file or version " + name)
        if args.out.exists() or args.out.is_symlink():
            raise ValueError("Destination changed")
        folder.rename(args.out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--local", type=Path, help="Use a complete local input set without network access")
    try:
        prepare(parser.parse_args())
    except (PermissionError, FileNotFoundError, TimeoutError, urllib.error.URLError, ConnectionError, http.client.IncompleteRead) as exc:
        print("SKIP3. Restore access or supply the public files with --local.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, zlib.error, struct.error) as exc:
        print("FAIL2. Check archive version, destination and integrity.", exc, file=sys.stderr)
        sys.exit(2)
