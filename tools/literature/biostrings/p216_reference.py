"""Recover the public P216 reference genome, release inputs, saved design and journal panels."""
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

COMMIT = "9244f6760b0a3200ad45389a65798217a05a49dc"
RELEASE = f"https://raw.githubusercontent.com/ValeraKus/mLOY_Exomes/{COMMIT}/"
BROAD = "https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/biostrings/P216-v1/"
ASSETS = {
    "Homo_sapiens_assembly38.fasta": (BROAD+"Homo_sapiens_assembly38.fasta?generation=1575676516681666",
        3249912778, "93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564"),
    "Homo_sapiens_assembly38.fasta.fai": (BROAD+"Homo_sapiens_assembly38.fasta.fai?generation=1575676516578189",
        160928, "edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b"),
    "2_match_autosomal_exons.R": (RELEASE+"scripts/2_match_autosomal_exons.R",
        3232, "edf9c6d8b7aaddb9d707c321c2af05404eced1b0163b16054973ace9c37def74"),
    "xgen_plus_spikein.GRCh38.mcas.count.bed": (RELEASE+"resources/xgen_plus_spikein.GRCh38.mcas.count.bed",
        7817225, "6f562eb26f4b5ceb2cbe5287bebee0a5106b0042be38ef4d37f598914da7a405"),
    "xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed": (RELEASE+"resources/xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed",
        5459, "1d31d0beac0003adc5d505c090e758de39cf54513ab545dd10ba2f49bf731165"),
    "published-reference-design.RData": (RELEASE+".RData",
        6056373, "53c9c09085a83da353b1dc1d4f9a919069eb7d10d003ec9fa0cc4a9c27a7120c"),
}


def recover(directory, old_receipt, receipt=None):
    directory.mkdir(parents=True, exist_ok=True)
    prior = json.loads(old_receipt.read_text())["journal_reference_tables"]
    refs = {name: dict(source=url, bytes=size, sha256=sha) for name, (url, size, sha) in ASSETS.items()}

    def one(item):
        name, source = item
        target = directory/name

        def check(path):
            if path.is_symlink() or path.stat().st_size != source["bytes"]:
                raise ValueError(f"Size or file type differs for {name}")
            with path.open("rb") as reader:
                if hashlib.file_digest(reader, "sha256").hexdigest() != source["sha256"]:
                    raise ValueError(f"Original SHA-256 differs for {name}")
        if not target.exists():
            with TemporaryDirectory(dir=directory) as tmp:
                part = Path(tmp)/name
                with urlopen(source["source"], timeout=180) as reader, part.open("xb") as output:
                    shutil.copyfileobj(reader, output, 1024*1024)
                check(part)
                part.replace(target)
        check(target)
        if receipt and name not in prior:
            source = mirror_original(target, name, source, PREFIX)
        return name, source

    with ThreadPoolExecutor(max_workers=4) as pool:
        entries = dict(pool.map(one, (refs | prior).items()))
    if receipt:
        with receipt.open("x", encoding="utf-8") as f:
            json.dump(dict(release_commit=COMMIT, original_public_files=entries, journal_generations_reused=list(prior)), f, indent=2)
            f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--journal-lock", type=Path, default=Path("docs/literature/mosdepth/P216-REFERENCES-GCS.json"))
    parser.add_argument("--archive-receipt", type=Path)
    a = parser.parse_args()
    recover(a.directory, a.journal_lock, a.archive_receipt)
