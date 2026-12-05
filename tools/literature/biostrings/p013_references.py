"""Recover the exact public inputs for the Biostrings matrix-method controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BIOSTRINGS = "https://raw.githubusercontent.com/Bioconductor/Biostrings/8e49c26a82ee068b460e9b40551cf1eecc1c6a61/"
SOURCES = {
    "HNF4alpha.rda": (BIOSTRINGS + "data/HNF4alpha.rda", 4533,
                      "ff4427e1a2f0baabc0a2181a11475e1292580d537121462047a7f68ae8731c38"),
    "matchPWM.R": (BIOSTRINGS + "R/matchPWM.R", 14086,
                   "98c889a3508cf7878445f3bbf06b4aead66a792870e46b2c0debfca95bef2f49"),
    "MA0139.1.json": ("https://jaspar.elixir.no/api/v1/matrix/MA0139.1/", 1331,
                      "992b916910ae2701f85ce0d6926e436099cc2d4e4d827cc67fec72726770af51"),
}
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/biostrings/p013-matrix-controls-v1/"


def recover(directory, receipt=None):
    directory.mkdir(exist_ok=True, parents=True)
    sources = {name: dict(source=url, bytes=size, sha256=expected) for name, (url, size, expected) in SOURCES.items()}
    paper = json.loads(Path(__file__).with_name("p013_sources.json").read_text())
    sources.update(paper["matrices"])
    sources.update(paper["scripts"])
    def fetch(item):
        name, info = item
        url, size, expected = info["source"], info["bytes"], info["sha256"]
        target = directory / name
        if target.exists():
            data = target.read_bytes()
        else:
            request = Request(url, headers={"User-Agent": "OmicsMatic-source-verification"})
            with urlopen(request, timeout=60) as response:
                data = response.read()
        if len(data) != size or hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"{name} differs from the frozen source. Restore its exact GCS generation.")
        if not target.exists():
            with TemporaryDirectory(dir=directory) as tmp:
                partial = Path(tmp) / name
                partial.write_bytes(data)
                partial.replace(target)
        if receipt:
            return name, mirror_original(target, name, info, PREFIX)
        return name, info
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = dict(pool.map(fetch, sources.items()))
    if receipt:
        with receipt.open("x", encoding="utf-8") as fp:
            json.dump({"public_reference_files": records}, fp, indent=2)
            fp.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--gcs-receipt", type=Path)
    args = parser.parse_args()
    recover(args.directory, args.gcs_receipt)
