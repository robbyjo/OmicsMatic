"""Measure recoverable original-mate records in bounded, coordinate-sorted P011 BAM prefixes."""
import argparse
import collections
import gzip
import hashlib
import json
import struct
import subprocess
from pathlib import Path


def complete_records(blob):
    payload = bytearray()
    offset = 0
    while len(blob) - offset >= 18:
        assert blob[offset:offset+4] == b"\x1f\x8b\x08\x04"
        size = struct.unpack_from("<H", blob, offset + 16)[0] + 1
        if offset + size > len(blob):
            break
        payload.extend(gzip.decompress(blob[offset:offset + size]))
        offset += size
    assert payload[:4] == b"BAM\1"
    ntext = struct.unpack_from("<i", payload, 4)[0]
    header = bytes(payload[8:8+ntext]).decode()
    i = 8+ntext
    nref = struct.unpack_from("<i", payload, i)[0]
    i += 4
    for _ in range(nref):
        n = struct.unpack_from("<i", payload, i)[0]
        i += 4+n+4
    nrecords = 0
    while i + 4 <= len(payload):
        n = struct.unpack_from("<i", payload, i)[0]
        assert n >= 32
        if i+4+n > len(payload):
            break
        i += 4+n
        nrecords += 1
    return bytes(payload[:i]), header, nrecords


def scan(file, samtools):
    payload, header, nrecords = complete_records(file.read_bytes())
    text = subprocess.check_output([samtools, "view", "-"], input=payload).decode().splitlines()
    assert len(text) == nrecords
    byname = collections.defaultdict(dict)
    bytag = collections.Counter()
    references = collections.Counter()
    seen_readgroups = collections.Counter()
    pair_cells = collections.Counter()
    pair_cell_tags = collections.Counter()
    for line in text:
        r = line.split("\t")
        references[r[2]] += 1
        flag = int(r[1])
        if flag & (0x100 | 0x800) or not flag & 0x1:
            continue
        if flag & 0x40 and flag & 0x80:
            continue
        which = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
        if which == 0 or r[9] == "*" or r[10] == "*" or "H" in r[5]:
            continue
        tags = {x[:2]: x.split(":", 2)[2] for x in r[11:]}
        bytag.update(tags.keys())
        seen_readgroups[tags.get("RG", "")] += 1
        byname[r[0]].setdefault(which, []).append((flag, r[9], r[10], tags))
    counts = collections.Counter()
    for name, sides in byname.items():
        if set(sides) != {1, 2}:
            counts["mate_absent"] += 1
            continue
        if any(len(v) != 1 for v in sides.values()):
            counts["ambiguous"] += 1
            continue
        a, b = sides[1][0], sides[2][0]
        counts["complete_primary_query_names"] += 1
        if not a[3].get("RG") or a[3].get("RG") != b[3].get("RG"):
            counts["different_or_absent_rg"] += 1
            continue
        counts["matching_read_group"] += 1
        pair_cells[a[3]["RG"]] += 1
        cell_tag = next((c for c in ("CB","CR","XC") if a[3].get(c) and a[3].get(c)==b[3].get(c)), None)
        if cell_tag:
            pair_cell_tags[cell_tag] += 1
    return dict(file=file.name, complete_bam_records=nrecords, pair_counts=dict(counts),
                observed_read_groups=len(seen_readgroups), matching_pair_group_count=len(pair_cells),
                pair_cell_tags=dict(pair_cell_tags), observed_tags=sorted(bytag),
                original_references=dict(references), dictionary_entries=sum(v.startswith("@SQ") for v in header.splitlines()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", nargs="+", required=True, type=Path)
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--ranges", required=True, type=Path, help="Recorded ENA HTTP range metadata")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    roster = json.loads(args.ranges.read_bytes())["ranges"]
    pinned = {r["basename"]: r for r in roster}
    assert len(args.bam) == len(pinned) == 4 and {f.name for f in args.bam} == pinned.keys()
    results = []
    for f in sorted(args.bam):
        row = pinned[f.name]
        assert f.stat().st_size == row["bytes"] == 4194304
        assert hashlib.sha256(f.read_bytes()).hexdigest() == row["sha256"]
        record = scan(f,args.samtools)
        record.update(run=row["run"], source_sha256=row["sha256"])
        assert set(record["original_references"]) == {"1"}
        results.append(record)
    assert [r["pair_cell_tags"]["CB"] for r in results] == [36730,36539,34945,34852]
    total = sum(r["complete_bam_records"] for r in results)
    qualified = sum(r["pair_cell_tags"]["CB"] for r in results)
    assert total == 290292 and qualified == 143066
    with args.out.open("x", encoding="utf-8") as fh:
        json.dump(dict(status="PASS", project="PRJNA1505691", complete_bam_records=total,
                       complete_primary_pairs_with_matching_read_group_and_cell=qualified, runs=results,
                       historical_study_realignment="skipped", required_inputs="A compatible chromosome 1 reference and verified historical per-cell metadata are required for a study-derived alignment. The official small control reference contains chromosomes 20-22."), fh, indent=2)
        fh.write("\n")
