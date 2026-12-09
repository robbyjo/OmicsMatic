"""Save the exact reusable public annotation crosswalk used for the TCGA PAAD comparison."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from study_network import CROSSWALK_SHA
from study_references import BASE


def publish(path):
    data = path.read_bytes()
    if len(data)!=22012 or hashlib.sha256(data).hexdigest()!=CROSSWALK_SHA:
        raise ValueError("Unexpected P134 symbol mapping")
    name="org.Hs.eg.db-3.23.1-P134-symbol-entrez.tsv"
    uri=BASE+name
    command=["gcloud","storage","objects","describe",uri,"--format=json"]
    desc=subprocess.run(command,capture_output=True)
    if desc.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True)
        desc=subprocess.run(command,capture_output=True,check=True)
    meta=json.loads(desc.stdout)
    ver=uri+"#"+str(meta["generation"])
    if subprocess.check_output(["gcloud","storage","cat",ver])!=data:
        raise ValueError("Annotation readback differs")
    return dict(source="org.Hs.eg.db 3.23.1; exact Entrez identifier query on P134 Table 10 symbols",
                accession_date="2026-Mar18", generator="study_paad.R", source_api="AnnotationDbi 1.74.0",
                uri=uri,generation=str(meta["generation"]),bytes=len(data),sha256=CROSSWALK_SHA,
                gcs_crc32c=meta["crc32c_hash"],full_generation_readback=True,
                restore=["gcloud","storage","cp",ver,"symbol-entrez.tsv"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("crosswalk",type=Path)
    parser.add_argument("report",type=Path)
    args=parser.parse_args()
    result=publish(args.crosswalk)
    with args.report.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
