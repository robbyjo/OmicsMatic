"""Preserve, restore, and check exact byte ranges for the two P008 Topic1 rank sets."""
import argparse
import csv
import hashlib
import json
import os
import tempfile
import zipfile
from pathlib import Path

CONTROLS = ("VERIFIED.json", "materialized-features.txt", "verified-spans.tsv")
PAYLOAD = "rank-source-ranges.bin"

def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()

def check_metadata(directory):
    meta = json.loads((directory / CONTROLS[0]).read_bytes())
    if meta.get("partial_cache") is not True:
        raise ValueError("Expected an explicitly partial ranking cache")
    if digest(directory / CONTROLS[1]) != meta["features_sha256"]:
        raise ValueError("Feature roster checksum mismatch")
    if digest(directory / CONTROLS[2]) != meta["verified_spans_sha256"]:
        raise ValueError("Range checksum roster mismatch")
    return meta

def spans(directory, meta):
    last_end = 0
    count = total = 0
    with (directory / CONTROLS[2]).open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            begin, end = int(row["start"]), int(row["end_exclusive"])
            if not 0 <= last_end <= begin < end <= meta["source_bytes"]:
                raise ValueError("Invalid or overlapping source ranges")
            last_end = end
            count += 1
            total += end - begin
            yield begin, end, row["sha256"]
    if count != meta["validated_ranges"] or total != meta["materialized_range_bytes"]:
        raise ValueError("Range denominators differ from source receipt")

def checked_copy(source, dest, size, expected):
    sha = hashlib.sha256()
    remaining = size
    while remaining:
        part = source.read(min(remaining, 4 * 1024**2))
        if not part:
            raise ValueError("Short ranking range")
        dest.write(part)
        sha.update(part)
        remaining -= len(part)
    if sha.hexdigest() != expected:
        raise ValueError("Ranking range checksum mismatch")

def pack(directory, archive):
    meta = check_metadata(directory)
    data = directory / meta["source_url"].rsplit("/", 1)[1]
    with data.open("rb") as source, zipfile.ZipFile(archive, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=3) as result:
        for name in CONTROLS:
            result.write(directory / name, arcname=name)
        with result.open(PAYLOAD, "w", force_zip64=True) as dest:
            for begin, end, expected in spans(directory, meta):
                source.seek(begin)
                checked_copy(source, dest, end - begin, expected)

def restore(archive, directory):
    if directory.exists():
        raise ValueError("Choose a new output directory for restoration")
    with tempfile.TemporaryDirectory(dir=directory.parent) as temp, zipfile.ZipFile(archive) as source:
        stage = Path(temp) / "restored"
        stage.mkdir()
        if sorted(source.namelist()) != sorted([*CONTROLS, PAYLOAD]):
            raise ValueError("Unexpected rank archive members")
        for name in CONTROLS:
            (stage / name).write_bytes(source.read(name))
        meta = check_metadata(stage)
        filename = meta["source_url"].rsplit("/", 1)[1]
        if filename != "hg38_screen_v10_clust.regions_vs_motifs.rankings.feather":
            raise ValueError("Unexpected ranking reference basename")
        with (stage / filename).open("xb") as dest, source.open(PAYLOAD) as data:
            dest.truncate(meta["source_bytes"])
            for begin, end, expected in spans(stage, meta):
                dest.seek(begin)
                checked_copy(data, dest, end - begin, expected)
            if data.read(1):
                raise ValueError("Unexpected trailing rank bytes")
        stage.rename(directory)

def check(directory, files):
    meta = check_metadata(directory)
    present = set((directory / CONTROLS[1]).read_text().splitlines())
    if "motifs" not in present or len(present) != meta["materialized_region_features"] + 1:
        raise ValueError("Partial cache has incomplete feature roster")
    verified = []
    for path in files:
        wanted = set(path.read_text().splitlines())
        missing = sorted(wanted - present)
        if not wanted or missing:
            raise ValueError(f"{path.name}: {len(missing)} uncached region requests; check the input roster before reading this partial Feather")
        verified.append({"roster": path.name, "unique_requested": len(wanted), "sha256": digest(path)})
    return {"all_motif_rows": meta["all_motif_rows"], "complete_source_regions": meta["complete_source_regions"],
            "covered_regions": meta["materialized_region_features"], "requests": verified}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    for name in ("pack", "restore"):
        action = sub.add_parser(name)
        action.add_argument("--directory", type=Path, required=True)
        action.add_argument("--archive", type=Path, required=True)
    action = sub.add_parser("check")
    action.add_argument("--directory", type=Path, required=True)
    action.add_argument("--requested", required=True, type=Path, nargs="+")
    args = parser.parse_args()
    if args.operation == "pack":
        pack(args.directory, args.archive)
    elif args.operation == "restore":
        restore(args.archive, args.directory)
    else:
        print(json.dumps(check(args.directory, args.requested), indent=2))

if __name__ == "__main__":
    main()
