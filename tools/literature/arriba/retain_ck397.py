"""Retain the full CK397 passing, discarded and independent STAR junction tables on the private analysis host."""
import argparse
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import tempfile

from replay_ck397 import sha


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2)
        stream.write("\n")


def verify(stored, expected):
    if stored.stat().st_mode & 0o077:
        raise ValueError("Stored archive permissions are too broad")
    with gzip.open(stored, "rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError("Stored archive differs on complete decompressed readback")


def retain(analysis, dest):
    os.umask(0o077)
    source = analysis / "CK397.json"
    receipt = json.loads(source.read_bytes())
    placements = analysis / "CK397-JUNCTION-PLACEMENTS.json"
    alignment = json.loads(placements.read_bytes())
    if not receipt["original_and_packaged_byte_equal"] or alignment["case_sha256"] != sha(source):
        raise ValueError("Passing, discarded and placement receipts must all identify the qualified run")
    if receipt["sra_sha256"] != "1e307648e60fc23c6667a332713c18a40ba06220164ca87f2872b7b36913458f":
        raise ValueError("Unexpected CK397 source accession digest")
    if receipt["binaries_sha256"]["omicsmatic-2554b8dd.jar"] != "2554b8ddf249192268f00754ec50c1cac8c0827f60a78cb7c018926f2d20759d":
        raise ValueError("Unexpected Arriba caller package")
    if not dest.is_absolute() or dest.parent.resolve() != dest.parent or dest.exists():
        raise ValueError("Choose a new private absolute destination with a real parent directory")
    targets = []
    for name in ("fusions.tsv", "fusions.discarded.tsv"):
        original, packaged = analysis/"original"/name, analysis/"packaged/results"/name
        expected = receipt["results"][name]["sha256"]
        if sha(original) != expected or sha(packaged) != expected:
            raise ValueError("Compared report bytes changed: " + name)
        targets.append((original, expected))
    junction = analysis / "aligned/Chimeric.out.junction"
    targets.append((junction, alignment["star_chimeric_alignments"]["source_table_sha256"]))
    stage = Path(tempfile.mkdtemp(prefix=".ck397-", dir=dest.parent))
    files = []
    for original, expected in targets:
        stored = stage / (original.name + ".gz")
        with original.open("rb") as inp, stored.open("xb") as f:
            with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0, compresslevel=6) as out:
                shutil.copyfileobj(inp, out, 1 << 20)
        verify(stored, expected)
        files.append(dict(file=stored.name, compressed_bytes=stored.stat().st_size, compressed_sha256=sha(stored),
                          uncompressed_bytes=original.stat().st_size, uncompressed_sha256=expected,
                          restore="gzip -dc "+shlex.quote(str(dest/stored.name))+" > "+shlex.quote(original.name)))
    record = dict(scope="Complete unmodified Arriba 1.2.0 passing and discarded tables, both identical to the packaged output, plus the full STAR 2.5.3a Chimeric.out.junction table used in the independent placement comparison.",
                  source=receipt["publication"], accession=receipt["accession"], timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  replay_sha256=sha(source), placement_evidence_sha256=sha(placements), inputs=receipt["input_sha256"],
                  binaries=receipt["binaries_sha256"], references=receipt["reference_sha256"], commands=receipt["commands"], files=files)
    write_json(stage/"MANIFEST.json", record)
    os.rename(stage, dest)
    if dest.stat().st_mode & 0o077 or (dest/"MANIFEST.json").stat().st_mode & 0o077:
        raise ValueError("Private directory or manifest permissions changed")
    for entry in files:
        path = dest / entry["file"]
        if sha(path) != entry["compressed_sha256"]:
            raise ValueError("Stored report changed during final placement")
        verify(path, entry["uncompressed_sha256"])
    return dict(status="Verified by complete compressed and decompressed readbacks after final placement",
                scope=record["scope"], host_account="Authorized Linux analysis account", storage="Private host filesystem",
                permissions="0700 directory and 0600 files", root=str(dest), manifest_sha256=sha(dest/"MANIFEST.json"),
                replay_sha256=sha(source), placement_evidence_sha256=sha(placements), files=files)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--analysis", type=Path, required=True)
    cli.add_argument("--destination", type=Path, required=True)
    cli.add_argument("--receipt", type=Path, required=True)
    args = cli.parse_args()
    if args.receipt.exists():
        cli.error("Choose a fresh receipt filename")
    write_json(args.receipt, retain(args.analysis.resolve(strict=True), args.destination))
