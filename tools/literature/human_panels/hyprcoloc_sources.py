# SPDX-License-Identifier: GPL-3.0-or-later
"""Acquire public summary statistics and the exact R002 preparation scripts."""

import argparse
import gzip
import hashlib
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hyprcoloc_matrix_verify import DIGESTS
from hyprcoloc_study_fetch import extract, fetch, request

R002 = ("https://raw.githubusercontent.com/bfairkun/ChromatinSplicingQTLs/"
        "8ccd94865dd673c15b2d4b32e335a57fc038abd9/")
SCORES = "output/hyprcoloc_results/ForColoc/MolColocStandard/snpscores.txt.gz"
FINNGEN_URL = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_"
R034 = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx"
WORKBOOK = "c33fae880d0ccdf7fea20154cf8168b3e3b0d029e8d39dec621260198736e862"
FINNGEN = {
    "E4_HYPERCHOL": "513614e666c93496d232b6ed9db80e87dbb496e96c13b1310257946b72c377f3",
    "E4_LIPOPROT": "59addf85687356a4ace9630cd551abbb123ece3f44148d1cb37f6c75ea511189",
    "I9_CHD": "cb7622f79b5028b53a16724d241db1910df80cd764a595e3a1b303fa082addde",
    "K11_CHOLELITH": "23420f1ac948df9ae0476e58de8d3f95dea745b9a2ade742ca10746c3a2bb8da"
}
PANEL_SHA256 = "706364f020024f5658dbb0d921f16f47cdfe6524a8f6dc043b4ef57fb248317d"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(path, raw, expected):
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError(f"Public source has changed for {path.name}")
    with path.open("xb") as f:
        f.write(raw)


def acquire(out):
    out.mkdir(parents=True, exist_ok=False)
    (out / "study").mkdir()
    for file, expected in DIGESTS.items():
        release = file.startswith("R002")
        url = R002 + (SCORES if release else "code/scripts/" + file)
        save(out / "study" / ("R002-snps.gz" if release else file), request(url), expected)
    save(out / "R034-6.xlsx", request(R034), WORKBOOK)
    for endpoint, expected in FINNGEN.items():
        folder = out / "native" / endpoint
        folder.mkdir(parents=True)
        url = FINNGEN_URL + endpoint + ".gz"
        with TemporaryDirectory(dir=folder) as tmp:
            path = Path(tmp) / "range.tsv.gz"
            extract(url, request(url + ".tbi"), 19, 11080000, 11140000, path)
            save(folder / "range.tsv", gzip.decompress(path.read_bytes()), expected)
    fetch(out / "ranges")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        acquire(args.out)
    except Exception as e:
        sys.exit(f"ERROR. {e}. Check source access and release versions, then retry in a new directory.")
