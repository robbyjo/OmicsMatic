"""Archive the original, full human GRCh38 reference only; verify its immutable generation."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from pinned_reference import mirror_original

NAME="GRCh38_indexed.tar.gz"
SIZE=4605680909
SHA="dc72eba2cccf1ec9fd1070d2452340a6d2e112741f8b3c475085b38457690833"
URL="https://s3.amazonaws.com/refs.ampliconrepository.org/data/module_support_files/AmpliconArchitect/"+NAME
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ampliconarchitect/GRCh38-2026-06-26/"


def main():
    p=argparse.ArgumentParser(__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.out.exists() or a.archive.name!=NAME:
        raise ValueError("Expected original reference basename and new receipt")
    with a.archive.open("rb") as f:
        if a.archive.stat().st_size!=SIZE or hashlib.file_digest(f,"sha256").hexdigest()!=SHA:
            raise ValueError("Original reference integrity check failed")
    meta={"name":NAME,"source":URL,"bytes":SIZE,"sha256":SHA,"upstream_etag":"7b21e57a3ddcf07a68e823a218c19737-269",
          "reference":"GCA_000001405.15_GRCh38_no_alt_analysis_set.fa","reference_bundle_release":"2026-06-26"}
    row=mirror_original(a.archive,NAME,meta,PREFIX)
    result={"status":"PASS","objects":[row],"scope":"Original human reference, matching annotations and BWA index. The public benchmark read library and all sample-level reconstruction products remain separate."}
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
