"""Fetch the four named public study files and optionally archive verified GCS generations."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from urllib.request import Request, urlopen

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/igraph/public-study-graphs-v1/"
SPRINGER = "https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2F"
SOURCES = {
    "41586_2023_6818_MOESM12_ESM.txt": (
        "P055 Supplementary Table 9", SPRINGER + "s41586-023-06818-7/MediaObjects/41586_2023_6818_MOESM12_ESM.txt",
        128397, "2e08fcd5e55170de68099b6ef4bcb9e139fea9fd38a2ab132c68fe74b6c4f093"),
    "PMC10719111.1.pdf": (
        "P055 article, Extended Data Figure 6b on page 24",
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC10719111.1/PMC10719111.1.pdf",
        19781912, "3c4022021f47d6af2122246f39616a87efd92dc3980f67cde3902f6e49db1331"),
    "41588_2025_2407_MOESM8_ESM.xlsx": (
        "P100 Source Data Figure 4", SPRINGER + "s41588-025-02407-8/MediaObjects/41588_2025_2407_MOESM8_ESM.xlsx",
        8638393, "5216a32587de3eed5a0ed6bac7b24e308ac10731673db362b9786c6cd656117c"),
    "LAMs_Functional_analysis.ipynb": (
        "P100 original notebook, identical to the Zenodo 17192831 deposited file",
        "https://raw.githubusercontent.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/"
        "85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb",
        23875686, "670f215a6aeb20e443177f442328c20da4579a4136011f247e763ac44254be13"),
}


def check(path, name):
    purpose, url, size, digest = SOURCES[name]
    with path.open("rb") as stream:
        if path.stat().st_size != size or hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"Source differs from the published edition: {name}")
    return dict(purpose=purpose, source=url, bytes=size, sha256=digest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--archive-receipt", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    if args.archive_receipt:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
    rows = []
    for name, (_, url, _, _) in SOURCES.items():
        path = args.directory / name
        if not path.exists():
            partial = path.with_suffix(path.suffix + ".part")
            with partial.open("xb") as target:
                try:
                    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic/igraph-study"}), timeout=120) as response:
                        shutil.copyfileobj(response, target)
                except BaseException:
                    partial.unlink()
                    raise
            check(partial, name)
            partial.replace(path)
        row = check(path, name)
        if args.archive_receipt:
            rows.append(mirror_original(path, name, row, PREFIX))
    if args.archive_receipt:
        args.archive_receipt.write_text(json.dumps({"objects": rows}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
