"""Pin the public P183 GWAS editions, European LD files and historical LAVA partition in GCS."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/lava/P183-C1QTNF4-AS1-v1/"
TAG = "https://raw.githubusercontent.com/josefin-werme/LAVA/6f993a3ca3a3708e6237bd2835449282ee65b901/"
ED = "https://datashare.ed.ac.uk/bitstreams/"
NAGEL = "https://zenodo.org/records/24593660/files/"
LD = "https://zenodo.org/records/7768714/files/"
SOURCES = {
    "menarche.zip": (
        "https://www.reprogen.org/Menarche_1KG_NatGen2017_WebsiteUpload.zip",
        "2a6ab7e6a0cb83c43ed7cd48939dca9d78110a4a4201b5ec3241d32effea9032",
    ),
    "neuroticism.gz": (
        NAGEL + "sumstats_neuroticism_ctg_format.txt.gz",
        "31d390d7c0aa796afcee1e18da4295448f66f7b8776b171d58c4b4f3bbe22008",
    ),
    "neuroticism-readme.txt": (
        NAGEL + "readme_ctg.txt",
        "c69cd4fa36e07404970901d9e187f9881364752b573fa76fb3d02e8c9665a33a",
    ),
    "Davies2018_OPEN_DATASET_summary_results.txt": (
        ED + "def9f088-4454-4cdf-8e34-f9ce978baac0/download",
        "01990c3e30661db518579d8f84dfddd7f79bc9b476e8a65b45d28c0489ca6573",
    ),
    "CP-readme.txt": (
        ED + "aef2f721-e898-48cf-8681-c6b7d1ecb9e1/download",
        "17c8f41a17da446c17581c54b92b84075d9620a139c7179a3eff90578d422862",
    ),
    "g1000_eur.zip": (
        "https://zenodo.org/records/24716621/files/g1000_eur.zip",
        "98e3c78c87d8c3b4114bd88cc5248e2281c694c3aeaec6d95a9aac2b1e45ddca",
    ),
    "ld-scores.tgz": (
        LD + "1000G_Phase3_ldscores.tgz",
        "470fe954080ba164f6b18ca2be8f8a6e2585d983b4a248556b5ffff2c3d0145f",
    ),
    "ld-weights.tgz": (
        LD + "1000G_Phase3_weights_hm3_no_MHC.tgz",
        "d3e29112c64766dcee0ad9ec69ebda3d24cbe29ddb559d75443b10bcf8756c91",
    ),
    "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile": (
        TAG + "support_data/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile",
        "462e81bce9ca85c9f11c0feb4d1bda24dd2c0fe095bfcc83fd32f77dff9a0882",
    ),
}


def archive(directory, out):
    if out.exists():
        raise ValueError("Choose a fresh receipt")

    def one(item):
        name, (url, expected) = item
        p = directory / name
        h = hashlib.sha256()
        with p.open("rb") as f:
            for block in iter(lambda: f.read(1048576), b""):
                h.update(block)
        if h.hexdigest() != expected:
            raise ValueError("Public input digest differs: " + name)
        return mirror_original(
            p,
            name,
            dict(file=name, source=url, bytes=p.stat().st_size, sha256=expected),
            PREFIX,
        )

    with ThreadPoolExecutor(max_workers=2) as pool:
        objects = list(pool.map(one, SOURCES.items()))
    record = dict(
        study="P183",
        objects=objects,
        study_supplements="../ecaviar/P183-REFERENCES-GCS.json",
        ldsc_source="https://github.com/CBIIT/ldsc/tree/b860edf3898318066eeb307b758e180040b611af",
        ldsc_archive_sha256="be1687092c928f7b5ccb91a02034ae81cee2423c69dfdb28753fe4f1fd1c65af",
        lava_sample_overlap_tutorial=TAG + "vignettes/sample_overlap.Rmd",
        lava_sample_overlap_tutorial_sha256="0fda10f529ecaaa082ca06fa356298b2f9a84329e81360d91920ad6ada380a20",
    )
    with out.open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_directory", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    archive(args.source_directory, args.out)
