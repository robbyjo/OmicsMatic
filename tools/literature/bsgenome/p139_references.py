"""Retrieve or mirror the P139-cited public hg19 assembly provider and aggregate ATAC intervals."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import urllib.request
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PROVIDER = "BSgenome.Hsapiens.UCSC.hg19_1.4.3.tar.gz"
REFS = {
    PROVIDER: ("https://bioconductor.posit.co/packages/3.22/data/annotation/src/contrib/" + PROVIDER,710245413,
               "5bfa65d7836449d9b30c356968497cdfaa98be48c4e329e71e8f8a120f3e9d1a"),
    "peaks.bed.gz":("https://zenodo.org/api/records/1405945/files/peaks.bed.gz/content",10705038,
                    "1c626aea07016c98fac06dd413fa6cb75df1b035a8bb867785eb0e17ca267885"),
    "README.txt":("https://zenodo.org/api/records/1405945/files/README.txt/content",5043,
                  "a3a7255678894553c3bc9ea99a1bc814a9d2104521f5d62e417e0a0ddebc18dd")
}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--references",type=Path,required=True)
    cli.add_argument("--archive-receipt",type=Path)
    a=cli.parse_args()
    a.references.mkdir(parents=True,exist_ok=True)
    records=[]
    for name,(url,size,sha) in REFS.items():
        p=a.references/name
        if not p.exists():
            part=p.with_name(name+".partial")
            with urllib.request.urlopen(url) as stream, part.open("xb") as dest:
                shutil.copyfileobj(stream,dest,1024*1024)
            if part.stat().st_size != size or digest(part) != sha:
                raise ValueError(f"Unexpected public reference download: {name}")
            part.rename(p)
        if p.stat().st_size != size or digest(p) != sha:
            raise ValueError(f"Unexpected public reference: {name}")
        if a.archive_receipt:
            records.append(mirror_original(p,name,{"source":url,"bytes":size,"sha256":sha},
                           "gs://fhs-data/joehanes/omicsmatic/references/bsgenome/P139-hg19-v1/"))
    if a.archive_receipt:
        a.archive_receipt.write_text(json.dumps({"paper":"P139","doi":"10.1038/s41588-024-01892-7",
            "study_input_doi":"10.5281/zenodo.1405945","objects":records},indent=2)+"\n")
