"""Prepare a create-only reference lock for the author's data-only East Asian example."""

import argparse
import hashlib
import json
import zipfile
from pathlib import Path

from original_data_compare import PREFIX, SOURCE

ARCHIVE = "FinestructureRexampledata.zip"
SHA = "50dab1d64006b1dab206a2921973d75869c4d1c1a6114ff26f8c35d3bfc4dec5"
URL = "https://people.maths.bris.ac.uk/~madjl/finestructure/" + ARCHIVE
GCS = "gs://fhs-data/joehanes/omicsmatic/references/finestructure/original-data-v1/"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Directory holding the Bristol ZIP")
    parser.add_argument("out", type=Path, help="New reference lock file")
    args = parser.parse_args()
    src = args.source / ARCHIVE
    with src.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == SHA
    sizes = {}
    with zipfile.ZipFile(src) as demo:
        assert sorted(demo.namelist()) == sorted(PREFIX + k for k in SOURCE)
        for suffix, sha in SOURCE.items():
            name = PREFIX + suffix
            payload = demo.read(name)
            assert hashlib.sha256(payload).hexdigest() == sha
            sizes[name] = {"sha256": sha, "bytes": len(payload)}
    result = {
        "gcs_bundle_prefix": GCS,
        "files": {ARCHIVE: dict(source_url=URL, bytes=src.stat().st_size, sha256=SHA)},
        "metadata": {"source_kind": "Author-distributed original example input and output archive",
                     "published_by": "Daniel Lawson, University of Bristol",
                     "source_description": "https://people.maths.bris.ac.uk/~madjl/finestructure/finestructureR.html",
                     "original_members": sizes, "contains_software": False,
                     "contains_new_outputs": False}
    }
    with args.out.open("x", encoding="utf-8") as f:
        f.write(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
