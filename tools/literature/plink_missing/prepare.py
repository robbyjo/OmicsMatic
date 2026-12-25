# SPDX-License-Identifier: GPL-3.0-or-later
"""Download only the named Windows PLINK 1.9 builds into a new validation directory."""
import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import urllib.request
from zipfile import ZipFile

# Project locks in plink_fisher/original.py and plink-runtime-lock.json.
BUILDS = {
    '20231018': ('fbed187dd72f5230b362de894ff394d729b1d607850a373305a76c05bc16c43e',
                 '9aa2fcc6bc452370552991e429f5fafe553348a8fcca8c8efb7eaf8ea335ad90'),
    '20260927': ('625538e0062eb9fad6c26a47c9f36b19d3ec0afe5053ec68ff5ff877a56676c6',
                 'efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b'),
}


def download(directory):
    directory.mkdir(parents=True, exist_ok=False)
    for date, (archive, binary) in BUILDS.items():
        url = f"https://s3.amazonaws.com/plink1-assets/plink_win64_{date}.zip"
        with urllib.request.urlopen(url, timeout=60) as stream:
            payload = stream.read(20_000_000)
        if sha256(payload).hexdigest() != archive:
            raise ValueError("Archive checksum mismatch for " + url)
        target = directory / date
        target.mkdir()
        with ZipFile(BytesIO(payload)) as z:
            for name in ('plink.exe', 'LICENSE'):
                data = z.read(name)
                if name == 'plink.exe' and sha256(data).hexdigest() != binary:
                    raise ValueError("PLINK executable checksum mismatch")
                (target / name).write_bytes(data)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    try:
        download(args.out)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(3, f"SKIP3. PLINK comparison unavailable. {error}. "
                       "Restore access or use the pinned builds locally. The Java scan needs no PLINK.\n")
