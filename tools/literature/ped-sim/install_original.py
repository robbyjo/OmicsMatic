#!/usr/bin/env python3
"""Build an unmodified, pinned original Linux ped-sim release in a new destination."""
import argparse
import hashlib
import io
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

RELEASES = {
    "1.4": ("86937a333b901211bd705219fca6f4df5ae751fa",
            "29c3e99ec10cacc40ab45f4c8136ba2652c7b059e640297436963144853c91cb"),
    "1.1.16": ("c7e74da4cdc3328623b1e8801c9cf4f5f16378e3",
               "93477a3b2bc2afbc5430e4bfd35d1a65094dddbed259a88ec57c84003745a31e")
}
LICENSE = "589ed823e9a84c56feb95ac58e7cf384626b9cbf4fda2a907bc36e103de1bad2"


def install(release, destination):
    commit, digest = RELEASES[release]
    destination = destination.resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() or destination.is_symlink():
        raise FileExistsError("Supply a new binary path")
    url = f"https://codeload.github.com/williamslab/ped-sim/tar.gz/{commit}"
    with urllib.request.urlopen(url, timeout=90) as archive:
        data = archive.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("Original source archive SHA-256 mismatch")
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        src = Path(temp, "ped-sim-" + commit)
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as source:
            for member in source:
                path = Path(member.name)
                if (path.is_absolute() or ".." in path.parts or path.parts[0] != src.name
                        or not (member.isfile() or member.isdir())):
                    raise ValueError("Unexpected upstream source entry")
            source.extractall(temp, filter="data")
        if hashlib.sha256((src / "LICENSE").read_bytes()).hexdigest() != LICENSE:
            raise ValueError("Original GPL license SHA-256 mismatch")
        subprocess.run(["make", "-j2"], cwd=src, check=True)
        binary = src / "ped-sim"
        probe = subprocess.run([binary], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if not re.search(rb"(?im)^Pedigree simulator!\s+v" + re.escape(release.encode()) + rb"\s+\(", probe.stdout):
            raise ValueError("Compiled binary failed its version check")
        staged = Path(temp, "install")
        shutil.copy2(binary, staged)
        os.link(staged, destination)
        print(f"ped-sim {release} {hashlib.sha256(destination.read_bytes()).hexdigest()} {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", choices=RELEASES, default="1.4")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    install(args.release, args.output)
