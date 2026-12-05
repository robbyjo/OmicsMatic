"""Verify and optionally archive the two additional public P192 CELLECT input releases."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen


PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/cellect/P192-v1/"
PULIT = "whradjbmi.giant-ukbb.meta-analysis.combined.23May2018.txt.gz"
SYMBOLS = "Homo_sapiens.GRCh38.ens_v90.ensembl2gene_name_version.txt"
SOURCES = {
    PULIT: {"source": "https://zenodo.org/records/1251813/files/" + PULIT,
            "bytes": 640381681, "source_md5": "500ee10b8406dc80394ad8cc968a4eb1",
            "sha256": "bf92fd4bd348886be172e2bd0832ef6cffe22202b0c3440a30bd420daaf724c8"},
    SYMBOLS: {"source": "https://media.githubusercontent.com/media/perslab/CELLECT/"
              "01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/data/maps/" + SYMBOLS,
              "bytes": 2703884, "sha256": "a83f34f08b8deff94243e83d08d0dcaf60c9e2e5e06b4fcaf6bec3f662954b56"}}


def verify(path, spec):
    sha, md5 = hashlib.sha256(), hashlib.md5()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            sha.update(block)
            md5.update(block)
    if (path.stat().st_size != spec["bytes"] or sha.hexdigest() != spec["sha256"] or
            ("source_md5" in spec and md5.hexdigest() != spec["source_md5"])):
        raise ValueError("Public source disagrees with size or digest: " + path.name)


def recover(originals, receipt):
    originals.mkdir(exist_ok=True, parents=True)
    records = []
    if receipt:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
    for name, spec in SOURCES.items():
        path = originals / name
        if not path.exists():
            with TemporaryDirectory(dir=originals) as temp:
                part = Path(temp) / name
                with urlopen(spec["source"], timeout=180) as source, part.open("xb") as target:
                    shutil.copyfileobj(source, target, length=2**20)
                verify(part, spec)
                part.replace(path)
        verify(path, spec)
        if receipt:
            records.append(mirror_original(path, name, spec, PREFIX))
    if receipt:
        receipt.write_text(json.dumps({"paper": "P192", "additional_cellect_inputs": records}, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals", type=Path)
    p.add_argument("--receipt", type=Path)
    args = p.parse_args()
    recover(args.originals, args.receipt)
