"""Verify and create-only archive the original inputs used by the two ancIBD controls."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original


GCS = "gs://fhs-data/joehanes/omicsmatic/references/ancibd/original-pair-v1/"
VIGNETTE = "https://www.dropbox.com/sh/q18yyrffbdj1yv1/AAC1apifYB_oKB8SNrmQQ-26a?dl=1"
CHR20 = "https://raw.githubusercontent.com/hringbauer/ancIBD/a8e0e9b0b476666f30b6884975859dc079a07287/docs/test/example_hazelton.ch20.h5"
SOURCES = {
    "data/vcf.raw/example_hazelton_chr3.vcf.gz": (84482985, "44cb1150ea05fbe835e9397a5a93745a3bf37082759dd325e61c4ee97c6470b3"),
    "data/filters/snps_bcftools_ch3.csv": (884592, "5b6b73808bdc66ab74ade3de9e7a742cbcca49e345c8be4a1cc9ed58f815b4f8"),
    "data/map/v51.1_1240k.snp": (77679819, "1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf"),
    "data/afs/v51.1_1240k_AF_ch3.tsv": (1741842, "9006eec00409d99cc0b9dc17a2a408adc7f7954cf5ca71d401d09fbf0e806700"),
    "release.ch20.h5": (6487609, "18f51a6f1ff2713299eefd6f9ebf2f9dd5b2d656c4a2263d024270c60b54f7e4"),
}


def archive(work):
    rows = []
    for member, (size, expected) in SOURCES.items():
        path = work / member
        with path.open("rb") as stream:
            if path.stat().st_size != size or hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError("Unexpected source input: " + member)
        info = {"source": CHR20 if member == "release.ch20.h5" else VIGNETTE,
                "bytes": size, "sha256": expected}
        if info["source"] == VIGNETTE:
            info.update(archive_member=member, archive_bytes=1332712796,
                        received_archive_sha256="877f6e5c30f528e870b9c164a0782a3db9ad9430b8af8ceb1aa1015a89e44a9b")
        else:
            info.update(git_blob_sha1="51656378a2ca88b0057689fe0d92b7cac5d4cb72")
        row = mirror_original(path, member, info, GCS)
        row["restore"][-1] = member
        rows.append(row)
    return {"scope": "Original author-distributed benchmark inputs. Restore the four members into their "
                     "relative data directories before preparing chromosome 3.", "objects": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    args.receipt.write_text(json.dumps(archive(args.work), indent=2) + "\n", encoding="utf-8")
