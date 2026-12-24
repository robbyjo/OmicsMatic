# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify local public P191 inputs or explicitly download the pinned originals."""
import argparse
import gzip
import hashlib
import json
import shutil
import sys
import tempfile
import urllib.request
from pathlib import Path


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(path, expected):
    if path.is_symlink() or not path.is_file() or digest(path) != expected:
        raise ValueError(f"Unexpected bytes or file type at {path}. Preserve your file and check the revision and line endings.")


def acquire(folder, info, fetch):
    folder.mkdir(exist_ok=True, parents=True)
    for name, item in info.items():
        path = folder / name
        if name != Path(name).name or not item["source"].startswith("https://"):
            raise ValueError("Unexpected source in the public reference manifest")
        if path.exists() or path.is_symlink():
            verify(path, item["sha256"])
        elif not fetch:
            raise FileNotFoundError(f"Missing {name}. Restore the public inputs or specify --download.")
        else:
            print(f"Downloading {name} ({item['bytes']:,} bytes)", flush=True)
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                staged = Path(tmp) / name
                with urllib.request.urlopen(item["source"], timeout=180) as response, staged.open("xb") as out:
                    shutil.copyfileobj(response, out, 1024 * 1024)
                verify(staged, item["sha256"])
                # Atomic, no replacement even if a second process has just installed the file.
                path.hardlink_to(staged)
    genome = folder / "hg38.fa"
    expected = info["hg38.fa.gz"]["uncompressed_sha256"]
    if genome.exists() or genome.is_symlink():
        verify(genome, expected)
    else:
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            staged = Path(tmp) / genome.name
            with gzip.open(folder / "hg38.fa.gz", "rb") as source, staged.open("xb") as out:
                shutil.copyfileobj(source, out, 1024 * 1024)
            verify(staged, expected)
            genome.hardlink_to(staged)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--download", action="store_true", help="Download only missing files, including the UCSC reference")
    args = parser.parse_args()
    results = Path(__file__).resolve().parents[3] / "docs/literature/emerge-weights/RESULTS.json"
    try:
        acquire(args.folder, json.loads(results.read_text(encoding="utf-8"))["inputs"], args.download)
    except (FileNotFoundError, PermissionError) as error:
        print(f"SKIP3. {error} Supply a readable local copy and a writable destination, then retry.", file=sys.stderr)
        return 3
    except (OSError, ValueError) as error:
        print(f"FAIL2. {error} Check the source, available space and hard-link support. "
              "Resolve the issue before using any files for scoring.", file=sys.stderr)
        return 2
    print("Verified the six original eMERGE tables, Hail chain, PGS000889 and hg38 reference.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
