"""Recover official software/control files and reuse the two public Colo829 fixture generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from setup_runtime import ASSETS, checked
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/mosdepth/three-releases-v1/"
COLO = ["Colo829-18_S3-sort.bam", "Colo829-18_S3-sort.bam.bai"]


def recover(directory, vardict_receipt, receipt):
    directory.mkdir(exist_ok=True, parents=True)
    previous = json.loads(vardict_receipt.read_text())["original_public_files"]
    assets = {**ASSETS, **{name: previous[name] for name in COLO}}
    def one(item):
        name, pin = item
        path = directory / name
        if not path.exists():
            with TemporaryDirectory(dir=directory) as temp:
                part = Path(temp)/name
                restored = False
                if name in COLO and shutil.which("gcloud"):
                    restored = subprocess.run(
                        ["gcloud", "storage", "cp", pin["uri"]+"#"+pin["generation"], part],
                        capture_output=True).returncode == 0
                if not restored:
                    with urlopen(pin["source"], timeout=120) as r, part.open("wb") as f:
                        shutil.copyfileobj(r, f)
                checked(part, pin)
                part.replace(path)
        checked(path, pin)
        if name in COLO:
            return name, pin
        if receipt:
            return name, mirror_original(path, name, pin, PREFIX)
        return name, pin
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = dict(pool.map(one, assets.items()))
    if receipt:
        receipt.write_text(json.dumps({"original_public_files": rows, "existing_vardict_generations_reused": COLO},
                                      indent=2)+"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--vardict-receipt", type=Path,
                    default=Path(__file__).resolve().parents[3]/"docs/literature/vardict/REFERENCE-GCS.json")
    ap.add_argument("--receipt", type=Path)
    a = ap.parse_args()
    recover(a.directory, a.vardict_receipt, a.receipt)
