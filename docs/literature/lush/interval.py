"""Reconstruct the released wheat chromosome 1A intervals. No third-party Python packages."""
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def extract(record, folder):
    size = record["range_bytes"]
    prefix = subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--location", "--max-time", "180",
        "--retry", "2", "--max-filesize", str(size), "--range", f"0-{size-1}", record["url"]
    ])
    if len(prefix) != size or hashlib.sha256(prefix).hexdigest() != record["prefix_sha256"]:
        raise ValueError("Unexpected source bytes for " + record["filename"])
    output = folder / record["filename"]
    previous = rows = 0
    names = []
    digest = hashlib.sha256()
    with gzip.GzipFile(fileobj=io.BytesIO(prefix), mode="rb") as source, output.open("xb") as f:
        with gzip.GzipFile(filename="", mode="wb", mtime=0, fileobj=f) as stream:
            for row in source:
                if row.startswith(b"#CHROM"):
                    names = row.rstrip().split(b"\t")[9:]
                if not row.startswith(b"#"):
                    chrom, raw_pos, _ = row.split(b"\t", 2)
                    pos = int(raw_pos)
                    if chrom != b"1A" or pos < previous:
                        raise ValueError("Unexpected chromosome or ordering")
                    previous = pos
                    if pos > 10000000:
                        break
                    rows += 1
                stream.write(row)
                digest.update(row)
    if (previous != record["first_excluded"] or rows != record["records"] or
            digest.hexdigest() != record["uncompressed_sha256"] or len(set(names)) != 736 or len(names) != 736):
        raise ValueError("Unexpected interval or incomplete cohort")
    return names


def prepare(out):
    if out.exists() or out.is_symlink():
        raise ValueError("Choose a new destination")
    records = json.loads(Path(__file__).with_name("sources.json").read_text())["intervals"]
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        folder = Path(tmp) / "intervals"
        folder.mkdir(mode=0o700)
        snps, indels = [extract(r, folder) for r in records]
        if snps != indels:
            raise ValueError("Sample order differs")
        if out.exists() or out.is_symlink():
            raise ValueError("Destination already exists")
        folder.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    try:
        prepare(parser.parse_args().out)
    except (FileNotFoundError, PermissionError, subprocess.CalledProcessError) as exc:
        print("SKIP3. Check curl, source availability and permissions or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, EOFError) as exc:
        print("FAIL2. Verify the v1.1 source and destination.", exc, file=sys.stderr)
        sys.exit(2)
