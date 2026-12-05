"""Verify, restore and optionally archive the public original sources and primate alignments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original
from runtime_install import HASHES, source_url

PAML_COMMIT = "4c7902fe972737ef5e80bb18f159a6e6acace3d3"
PAML = f"https://raw.githubusercontent.com/abacus-gene/paml/{PAML_COMMIT}/examples/mtCDNA/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/fasttree/primate-controls-v1/"
SOURCES = {
    "mtCDNApri.aa": (PAML+"mtCDNApri.aa", 23458, "b892bcb304177b12cf8b4acb0d28f50543ff9b34dd7eb8b258f7ae32299d5f8d"),
    "mtCDNApri.nuc": (PAML+"mtCDNApri.nuc", 72027, "a61c88fa78bd12cd7ebc3261070948e50b372c7311d5f156cc7479eeb7fd3d2f"),
    "mtCDNA.README.txt": (PAML+"README.txt", 3519, "8930a1a54c69eeb79a38a238bcba8571a4c294020620698a1088c86150af8c7c"),
    "FastTree-2.1.10.c": (source_url("2.1.10"), 390916, HASHES["2.1.10"]),
    "FastTree-2.1.11.c": (source_url("2.1.11"), 395543, HASHES["2.1.11"]),
}


def recover(directory, receipt=None):
    directory.mkdir(parents=True, exist_ok=True)
    def one(item):
        name, (url, size, sha) = item
        target = directory / name
        def verify(path):
            if path.is_symlink() or path.stat().st_size != size or hashlib.sha256(path.read_bytes()).hexdigest() != sha:
                raise ValueError("Pinned original differs for "+name)
        if not target.exists():
            with TemporaryDirectory(dir=directory) as tmp:
                local = Path(tmp) / name
                with urlopen(url, timeout=90) as source, local.open("xb") as destination:
                    shutil.copyfileobj(source, destination)
                verify(local)
                local.replace(target)
        verify(target)
        row = dict(source=url, bytes=size, sha256=sha)
        return name, mirror_original(target, name, row, PREFIX) if receipt else row
    with ThreadPoolExecutor(max_workers=3) as pool:
        files = dict(pool.map(one, SOURCES.items()))
    if receipt:
        with receipt.open("x", encoding="utf-8") as out:
            json.dump(dict(public_reference_files=files), out, indent=2)
            out.write("\n")
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--gcs-receipt", type=Path)
    args = parser.parse_args()
    recover(args.directory, args.gcs_receipt)
