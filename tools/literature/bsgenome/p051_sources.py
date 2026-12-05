"""Archive the published P051 DOGMA object, sample map and pinned mouse reference data package."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266930/suppl/"
BIOC = "https://bioconductor.posit.co/packages/3.20/data/annotation/src/contrib/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/bsgenome/P051-mm10-v1/"
SOURCES = {
    "mm10.chromAlias.txt": ("https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/", 2532,
                            "72a577fbe489144037c396eae1a56816349bb9a511fc6002c48da1ee6a854645"),
    "GSE266930_dogma_raw.rds.gz": (GEO, 92230567, "941bb3cd174f014bb2be328fdef877ae877eb3e6c65adc3516cec29c6a03f3fb"),
    "GSE266930_samples_map_dogma_GEO.csv.gz": (GEO, 225, "9987b57ebd2beb58db3eba5140149f683c78dc94f7066f9404da1c933c00b7be"),
    "BSgenome.Mmusculus.UCSC.mm10_1.4.3.tar.gz": (BIOC, 649827309, "dcf602bf9fadf1ef4ce70e0c0fc92b6435467df5affe7d0872d88a93b99ff9ee"),
}


def archive(directory):
    rows = []
    for name, (base, size, digest) in SOURCES.items():
        path = directory / name
        with path.open("rb") as stream:
            if path.stat().st_size != size or hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError("Pinned original differs: " + name)
        if base == BIOC:
            with path.open("rb") as stream:
                if hashlib.file_digest(stream, "md5").hexdigest() != "ffddc2e035527ed1a1e201ac4cc0b1f3":
                    raise ValueError("Bioconductor package index MD5 differs")
        rows.append(mirror_original(path, name, dict(source=base + name, bytes=size, sha256=digest), PREFIX))
    return dict(paper="P051", doi="10.1038/s41586-025-09807-0", geo_series="GSE266930",
                genome_data_package="BSgenome.Mmusculus.UCSC.mm10 1.4.3", objects=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    args.receipt.write_text(json.dumps(archive(args.directory), indent=2) + "\n", encoding="utf-8")
