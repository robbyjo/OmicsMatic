"""Recover exact P097 publisher files and the Biostrings release used in the paper."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695657.1/"
BOOK = "41588_2025_2413_MOESM10_ESM.xlsx"
FIGURES = "41588_2025_2413_MOESM9_ESM.pdf"
INFORMATION = "41588_2025_2413_MOESM1_ESM.pdf"
BIOSTRINGS = "Biostrings_2.60.2.tar.gz"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/biostrings/P097-peptide-v1/"
FILES = {
    BOOK: (BASE + BOOK, 20069447, "7214c9fb3b735de3962b65cafa27668ada0461ed1475c2856f3b58ab939775c8"),
    FIGURES: (BASE + FIGURES, 1436419, "01d0d2fa47e49bd6d1fb4d58cee5293dc638b222aede6fc2dd126e912655989e"),
    INFORMATION: (BASE + INFORMATION, 9037614, "3c2e7d1f9e80f519754da8ae8d0d4c29ebb2cafcff4d3e6dcec0680ab2fc8123"),
    BIOSTRINGS: ("https://bioconductor.org/packages/3.13/bioc/src/contrib/" + BIOSTRINGS, 12645733,
                 "5079e73d1534d41e47142f73aabaaf21bd2b9fc4ab39b5b63a0a50c2c173202a"),
}


def recover(directory, receipt):
    directory.mkdir(parents=True, exist_ok=True)
    inventory = {}
    for name, (url, size, digest) in FILES.items():
        target = directory / name

        def verify(path):
            if path.is_symlink() or path.stat().st_size != size or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
                raise ValueError("Expected the pinned original for " + name)
        if not target.exists():
            with TemporaryDirectory(dir=directory) as tmp:
                part = Path(tmp) / name
                with urlopen(url, timeout=120) as source, part.open("xb") as out:
                    shutil.copyfileobj(source, out)
                verify(part)
                part.replace(target)
        verify(target)
        if receipt:
            inventory[name] = mirror_original(target, name, dict(source=url, bytes=size, sha256=digest), PREFIX)
    if receipt:
        with receipt.open("x", encoding="utf-8") as out:
            json.dump({"public_reference_files": inventory}, out, indent=2)
            out.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--gcs-receipt", type=Path)
    args = parser.parse_args()
    recover(args.directory, args.gcs_receipt)
