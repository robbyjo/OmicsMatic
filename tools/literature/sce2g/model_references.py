"""Recover the pinned ATAC release assets and published PBMC input as public references."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from export_models import COMMIT, FILES, INPUTS
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

MODEL = "scATAC_powerlaw_v3"
RAW = "https://raw.githubusercontent.com/EngreitzLab/scE2G/" + COMMIT + "/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/sce2g/P153-ATAC-v1/"
ATAC = "https://data.broadinstitute.org/scE2Gpredictions/PBMC_9_Cell_Types/scE2G/pairs.E2G.scE2G_ATAC.res.17_B.tsv.gz"
ASSETS = {MODEL + "/" + n: (RAW + "models/" + MODEL + "/" + n, size, h)
          for n, size, h in zip(FILES, (453, 952, 132525), INPUTS[MODEL])}
ASSETS.update({"PBMC_ATAC_17_B.tsv.gz": (ATAC, 704520152, "242c993b0ec8ab2338a03696dccf19ae98afaa04f8fbd27784d7d88061a8fb6b"),
               "LICENSE": (RAW + "LICENSE.txt", 1084, "d373bf4293f479676094d8206f911bf243fe8ba68dbedf84a580ae1ef6da721d")})


def verify(path, size, sha):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    if h.hexdigest() != sha or path.stat().st_size != size:
        raise ValueError("Unexpected first-party source bytes in " + str(path))


def recover(directory, receipt):
    records = {}
    for name, (url, size, sha) in ASSETS.items():
        path = directory / name
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=path.parent) as tmp:
                part = Path(tmp) / "download"
                with urlopen(url, timeout=180) as reader, part.open("xb") as target:
                    shutil.copyfileobj(reader, target, length=2**20)
                verify(part, size, sha)
                part.replace(path)
        verify(path, size, sha)
        if receipt:
            records[name] = mirror_original(path, name, dict(source=url, bytes=size, sha256=sha), PREFIX)
    if receipt:
        receipt.write_text(json.dumps({"release": "1.3", "source_commit": COMMIT,
            "multiome_and_original_scoring_code": "P153-BCELL-REFERENCES.json",
            "atac_reference_files": records}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    recover(args.directory, args.receipt)
