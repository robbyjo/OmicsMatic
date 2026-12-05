"""Archive the two redistributable 7.5.1 human reference tables, with attribution."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/msigdbr/7.5.1-human-H-C8-v1/"
SOURCE = "https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz"
TERMS = "https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp"
TABLES = {
    "H": (8209, 1356521, "03730ab793d91274c9a0bf432e75ef48e9bd88298d334f23e6008539b2ee916b"),
    "C8": (130604, 47417183, "fe2d3ef6559c58c5d31e21289d0bb14937a9fe84d26f6120415885b9a57824f5"),
}


def publish(baseline, attribution, staging):
    staging.mkdir(mode=0o700)
    if attribution.name != "ATTRIBUTION.md":
        raise ValueError("Supply the project MSigDB attribution file.")
    with attribution.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    records = [mirror_original(attribution, attribution.name,
               {"purpose": "CC BY 4.0 attribution and export details", "source": TERMS,
                "bytes": attribution.stat().st_size, "sha256": digest}, PREFIX)]
    for collection, (rows, size, expected) in TABLES.items():
        output = staging / f"{collection}.tsv"
        with gzip.open(baseline / f"{collection}.tsv.gz", "rb") as source, output.open("xb") as dest:
            shutil.copyfileobj(source, dest)
        with output.open("rb") as source:
            if output.stat().st_size != size or hashlib.file_digest(source, "sha256").hexdigest() != expected:
                raise ValueError(f"{collection} differs from the original human package output.")
        metadata = {"source": SOURCE, "source_sha256": "dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca",
                    "collection": collection, "species": "Homo sapiens", "license": TERMS, "rows": rows,
                    "columns": 15, "bytes": size, "sha256": expected}
        records.append(mirror_original(output, output.name, metadata, PREFIX))
    (staging / "PUBLIC-REFERENCES.json").write_text(
        json.dumps({"release": "7.5.1", "prefix": PREFIX, "objects": records}, indent=2) + "\n",
        encoding="utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ("baseline", "attribution", "staging"):
        cli.add_argument(arg, type=Path)
    publish(**vars(cli.parse_args()))
