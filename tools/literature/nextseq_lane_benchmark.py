"""Repack public MiSeq clusters into a multi-tile lane and check FASTQ against the released digest.

Run in a new directory containing flowcell.tar.gz, sheet.csv and vendor.json restored as
described in docs/bcl-fastq.md. The three tile identifiers are technical partitions.
"""
import argparse
import gzip
import hashlib
import json
import re
import struct
import tarfile
import xml.etree.ElementTree as ET
import zlib
from itertools import zip_longest
from pathlib import Path

TILES = (1101, 1102, 1103)
LENGTHS = (196613, 211309, 265335)
SOURCE_DIR = "220422_M11111_0222_000000000-K9H97"
DIGEST = "0675fb6365322eaafb33c0f8e862b54b"
ORIGINALS = {"flowcell.tar.gz": "f1f91cf58bbc67d22a30a2057dc6c86a681b21e9ce8cc49789e4cea031862330",
             "sheet.csv": "4d483f493e140b588bbbbc81ede2999e8c73b9655e304733b17e3a150ee2a06e",
             "vendor.json": "e8be21f491c40f6b52e4d909ad1fe2a074e8a340f6af376f5f4be5f06bdeebc0"}


def bgzf(block):
    compressor = zlib.compressobj(5, zlib.DEFLATED, -15)
    data = compressor.compress(block) + compressor.flush()
    header = bytes.fromhex("1f8b08040000000000ff060042430200") + struct.pack("<H", len(data) + 25)
    return header + data + struct.pack("<II", zlib.crc32(block), len(block))


def write_cycle(path, payload):
    pointers = []
    with path.open("xb") as output:
        output.write(bgzf(payload[:4]))
        start = 4
        for size in LENGTHS:
            pointers.append(output.tell() << 16)
            end = start + size
            while start < end:
                stop = min(start + 32768, end)
                output.write(bgzf(payload[start:stop]))
                start = stop
        output.write(bgzf(b""))
    Path(str(path) + ".bci").write_bytes(struct.pack("<II3Q", 0, len(TILES), *pointers))


def prepare():
    for source, expected in ORIGINALS.items():
        with open(source, "rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == expected, source
    lane = Path("run/Data/Intensities/BaseCalls/L001")
    lane.mkdir(parents=True)
    positions = Path("run/Data/Intensities/L001")
    positions.mkdir()
    with tarfile.open("flowcell.tar.gz") as archive:
        def member(name):
            return archive.extractfile(archive.getmember(SOURCE_DIR + "/" + name)).read()
        xml = ET.fromstring(member("RunInfo.xml"))
        xml.find(".//FlowcellLayout").attrib.update(SurfaceCount="1", TileCount="3")
        Path("run/RunInfo.xml").write_bytes(ET.tostring(xml))
        prefix = "Data/Intensities/BaseCalls/L001/"
        (lane / "s_1.bci").write_bytes(b"".join(struct.pack("<II", t, n) for t, n in zip(TILES, LENGTHS)))
        (lane / "s_1.filter").write_bytes(member(prefix + "s_1_1101.filter"))
        (positions / "s_1.locs").write_bytes(member("Data/Intensities/L001/s_1_1101.locs"))
        for cycle in range(1, 111):
            payload = member(prefix + f"C{cycle}.1/s_1_1101.bcl")
            assert len(payload) - 4 == struct.unpack_from("<I", payload)[0] == sum(LENGTHS)
            write_cycle(lane / f"{cycle:04d}.bcl.bgzf", payload)


def reads(path):
    with gzip.open(path, "rb") as stream:
        while header := stream.readline():
            seq, sep, qual = stream.readline(), stream.readline(), stream.readline()
            assert header.startswith(b"@") and sep == b"+\n" and len(seq) == len(qual) == 111
            yield header, seq, sep, qual


def compare(picard_path):
    pf = Path("run/Data/Intensities/BaseCalls/L001/s_1.filter").read_bytes()[12:]
    assert len(pf) == sum(LENGTHS) and set(pf) == {0, 1}
    offset = 0
    counts = []
    for length in LENGTHS:
        counts.append(sum(pf[offset:offset + length]))
        offset += length
    assert sum(counts) == 617038
    wanted_tiles = (t for t, n in zip(TILES, counts) for _ in range(n))
    counters = dict(picard_coordinate_rounding_differences=0)
    native = reads("full/results/Sample1_S1_L001_R1_001.fastq.gz")
    selected = iter(reads("subset/results/Sample1_S1_L001_R1_001.fastq.gz"))
    digest = hashlib.md5()
    for tile, record, direct in zip_longest(wanted_tiles, native, reads(picard_path)):
        assert tile is not None and record is not None and direct is not None
        parts = record[0].rstrip(b"\n").split(b":", 5)
        assert parts[4] == str(tile).encode() and record[1:] == direct[1:]
        assert record[0].split(b" ",1)[0].rsplit(b":",2)[0] == direct[0].split(b" ",1)[0].rsplit(b":",2)[0]
        left = [int(v) for v in record[0].split(b" ",1)[0].rsplit(b":",2)[1:]]
        right = [int(v) for v in direct[0].split(b" ",1)[0].rsplit(b":",2)[1:]]
        assert all(abs(a-b) <= 1 for a,b in zip(left,right))
        counters["picard_coordinate_rounding_differences"] += int(left != right)
        if tile == TILES[1]:
            assert record == next(selected)
        parts[4] = b"1101"
        digest.update(b":".join(parts) + b"\n")
        for line in record[1:]:
            digest.update(line)
    assert next(selected, None) is None
    released = Path("vendor.json").read_text()
    assert "Sample1_S1_L001_R1_001.fastq.gz:md5," + digest.hexdigest() in released and digest.hexdigest() == DIGEST
    stats = Path("full/results/tiles.tsv").read_text().splitlines()[1:]
    assert [(int(v[1]),int(v[2]),int(v[3])) for v in (line.split("\t") for line in stats)] == list(zip(TILES,LENGTHS,counts))
    print(json.dumps(dict(source="Public MiSeq run re-encoded as a NextSeq-style aggregated lane",
                          raw_clusters=sum(LENGTHS), passing_clusters=sum(counts), per_tile_passing=counts,
                          subset_exact_matches=counts[1], cycles=110, vendor_restored_tile_fastq_md5=DIGEST,
                          picard_equal_bases_qualities_and_order=sum(counts), **counters), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["prepare", "compare"])
    parser.add_argument("--picard-fastq", type=Path)
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare()
    else:
        if not args.picard_fastq:
            parser.error("compare needs --picard-fastq")
        compare(args.picard_fastq)
