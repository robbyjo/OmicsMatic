#!/usr/bin/env python3
"""Check BGEN indexing and raw extraction against independently encoded examples."""
import argparse
import sqlite3
import struct
import subprocess
import tempfile
import zlib
from pathlib import Path


def u32(n):
    return struct.pack("<I", n)


def word(value):
    return struct.pack("<H", len(value)) + value


def record(layout, compression, variant, position):
    prefix = word(b"id") + word(variant) + word(b"07") + u32(position)
    alleles = (b"A", b"G") if layout == 1 else (b"A", b"G", b"T")
    prefix = u32(2) + prefix if layout == 1 else prefix + struct.pack("<H", 3)
    prefix += b"".join(u32(len(a)) + a for a in alleles)
    if layout == 1:
        raw = struct.pack("<6H", 32768, 0, 0, 0, 0, 0)
    else:
        # Two phased samples, ploidies one and two. The diploid call is missing.
        raw = u32(2) + struct.pack("<H", 3) + bytes([1, 2, 1, 130, 1, 8, 77, 83, 0, 0, 0, 0])
    if compression:
        packed = (u32(len(raw)) if layout == 2 else b"") + zlib.compress(raw)
        return prefix + u32(len(packed)) + packed
    return prefix + (u32(len(raw)) if layout == 2 else b"") + raw


def check(jar, layout, compression, folder):
    def header(count):
        return (u32(20) + u32(20) + u32(count) + u32(2) + b"bgen"
                + u32((layout << 2) | compression))

    first = record(layout, compression, b"rs7", 7)
    second = record(layout, compression, b"rs8", 8)
    source = folder / "pair.bgen"
    source.write_bytes(header(2) + first + second)
    ranges = folder / "select.txt"
    ranges.write_text("07:8-8\n", encoding="ascii")
    index = folder / "index" / "data.bgen.bgi"
    for op, arguments in [
        ("index", []),
        ("extract", ["--index", index, "--include-ranges", ranges]),
    ]:
        subprocess.run(["java", "-jar", jar, "bgenix", op, "--input", source,
                        "--out", folder / op, *arguments, "--no-log", "--no-config"], check=True)
    db = sqlite3.connect(index.as_uri() + "?mode=ro", uri=True)
    try:
        offsets = db.execute("SELECT position, file_start_position, size_in_bytes, number_of_alleles "
                             "FROM Variant ORDER BY position").fetchall()
        k = 2 if layout == 1 else 3
        if offsets != [(7, 24, len(first), k), (8, 24 + len(first), len(second), k)]:
            raise ValueError("Unexpected variant index rows")
    finally:
        db.close()
    if (folder / "extract" / "data.bgen").read_bytes() != header(1) + second:
        raise ValueError("Header, marker, allele, phase, ploidy or probability bytes changed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    args = parser.parse_args()
    for version in (1, 2):
        for codec in (0, 1):
            with tempfile.TemporaryDirectory(prefix="bgenix-format-") as temp:
                check(args.jar.resolve(), version, codec, Path(temp).resolve())
            print(f"PASS layout {version}, compression {codec}")
