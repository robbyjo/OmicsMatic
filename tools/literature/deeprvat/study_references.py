"""Archive the two DeepRVAT study workbooks, authors' analysis code and released population table."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original


PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/deeprvat/p141-p154-studies-v1/"
P141 = "41588_2026_2705_MOESM4_ESM.xlsx"
P154 = "41588_2024_1919_MOESM4_ESM.xlsx"
RESULTS = "UKBB_470k_deeprvat_results.csv"
CODE = "deeprvat-analysis.zip"
INDEX = "1kGP_high_coverage_Illumina.chr3.filtered.SNV_INDEL_SV_phased_panel.vcf.gz.tbi"
FILES = {
    INDEX: ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/" + INDEX, "58c7e717b528b08d0072a590b0e2208dec998e38eb7427371826852c1cbc1cef"),
    P141: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/" + P141, "348e7beb0d151eac2af7128b9488a3115fae1c381240a4ed795858bb4be916f8"),
    P154: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/" + P154, "9d788fe7a1b88001d3acd6db689bff876d8c94bb09124f81855e2bd36818b0c1"),
    RESULTS: ("https://zenodo.org/records/12736824/files/" + RESULTS, "18edf319ecd1ac2060cd99824e5101acf871a325398fe997489484452dca506b"),
    CODE: ("https://zenodo.org/records/12742896/files/" + CODE, "06fbaef3ac961f9c82fae9102c0bce2c3f95f792974d59ed54544a3151639afe"),
}


def verified(originals, name):
    path = originals / name
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if digest != FILES[name][1]:
        raise ValueError(f"Unexpected public source bytes for {name}")
    return path


def archive(originals, output):
    sources = {}
    for name, (source, digest) in FILES.items():
        path = verified(originals, name)
        metadata = {"source": source, "bytes": path.stat().st_size, "sha256": digest}
        sources[name] = mirror_original(path, name, metadata, PREFIX)
    output.write_text(json.dumps({"files": sources}, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("originals", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    archive(args.originals, args.receipt)
