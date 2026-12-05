"""Restore public GEO expression inputs and the published table of downstream CELLECT results."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/cellex/P192-v1/"
COHORTS = {"KOBS": "GSE269926", "CRYO": "GSE236708", "RYSA": "GSE274778"}
DOI = "10.1016/j.ajhg.2024.10.001"
PINS = {
    "GSE236708_barcodes.tsv.gz": (206228, "d3e39cedf5578a9d34f6f8bc8633cc6cb834f27b2b3ee85ddd47824bc72de68c"),
    "GSE236708_features.tsv.gz": (104603, "653ce171552d68c2efa84f3a549f9fe7eed5d5b03a0e963e75662594c5a72cce"),
    "GSE236708_matrix.mtx.gz": (103643345, "95e6db5800bc5c1ce6fd9254dce85fad60ec49aa581322626f064916e91d4a60"),
    "GSE236708_meta_data.tsv.gz": (235877, "dc0c7b29386a469c00bd072ac3718b3aca89c2076bde77c690441c489b02d4d7"),
    "GSE269926_barcodes.tsv.gz": (31520, "2dcc663bec4436e1083c237f918935cd956857bc3f020c7a7220cc553f427cdf"),
    "GSE269926_features.tsv.gz": (242430, "9196fd9c347e18e5301a6440ed8635e9402ac36c70063969227a3f366564383c"),
    "GSE269926_matrix.mtx.gz": (28875618, "f304ac4372e8f06ac1ed35cbf49dd3cdd9915866ed4ff2d0d15da9ffe4c8778a"),
    "GSE269926_meta_data.tsv.gz": (38868, "3d5f4505f6aa823e1e8e3fe0d630d49e1ea17a5f8228eed825d7461aa9267c76"),
    "GSE274778_barcodes.tsv.gz": (371723, "ad92d540fab493b461234c6d09f11f094e52f19043643d851255a3c1f9d17895"),
    "GSE274778_features.tsv.gz": (122411, "aebdd9a07e632d57e53726a90cbd2e5fc51f148f26bb59fcb31e8fae86c6d43c"),
    "GSE274778_matrix.mtx.gz": (364084900, "be638574e6547ef8573bae93a0d03e16664dd607375b39f356ec820328b3e701"),
    "GSE274778_meta_data.tsv.gz": (451838, "d60431ecdc611220e6612893d9f8c94946b44e21ce25c7eb554cb5eab277b57d"),
    "mmc2.xlsx": (793662, "5318f1443ae80fd4e4eeff95dc332448696811ead5c54b1ba6fc4a5836b13e6b"),
}


def source_url(name):
    if name == "mmc2.xlsx":
        return "https://pmc-oa-opendata.s3.amazonaws.com/PMC11568758.1/mmc2.xlsx"
    series = name.split("_")[0]
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{series[:-3]}nnn/{series}/suppl/{name}"


def verify(path):
    with path.open("rb") as stream:
        actual = (path.stat().st_size, hashlib.file_digest(stream, "sha256").hexdigest())
    if actual != PINS[path.name]:
        raise ValueError(f"Original source size or digest differs for {path.name}")


def recover(originals, receipt=None):
    originals.mkdir(exist_ok=True, parents=True)
    records = []
    if receipt:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
    for name, (size, sha) in PINS.items():
        path = originals / name
        url = source_url(name)
        if not path.exists():
            with TemporaryDirectory(dir=originals) as temporary:
                part = Path(temporary) / name
                with urlopen(url, timeout=180) as source, part.open("xb") as target:
                    shutil.copyfileobj(source, target, length=2**20)
                verify(part)
                part.replace(path)
        verify(path)
        if receipt:
            records.append(mirror_original(path, name, {"source": url, "bytes": size, "sha256": sha}, PREFIX))
    if receipt:
        receipt.write_text(json.dumps({"doi": DOI, "objects": records}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals", type=Path)
    p.add_argument("--public-reference-receipt", type=Path)
    args = p.parse_args()
    recover(args.originals, args.public_reference_receipt)
