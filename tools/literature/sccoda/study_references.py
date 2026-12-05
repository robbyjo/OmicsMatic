"""Archive composition-only projections of public P046 source tables and verify the pinned P225 public article."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

from study_inputs import ORIGINAL_HASHES, P046_MEMBER, P046_ZIP, P225_XML

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original
from hicpro_contacts.archive import readback

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/sccoda/P046-composition-v1/"


def archive(inputs, p225_receipt, dest):
    projections=[
        (inputs/"P046-cells.tsv","cell-classes.tsv","Tab7_3 rows 4–29382; B (Replicate), M (class), I (Condition), in released row order. No barcodes or expression."),
        (inputs/"P046-all/counts.tsv","counts.tsv","Tab7_5 A3:I15; sample_id header for replicate, integer counts in author row and column order."),
        (inputs/"P046-all/covariates.tsv","covariates.tsv","Tab7_3 Replicate / Condition joined uniquely to Tab7_5 replicate rows."),
    ]
    saved=[]
    for path,name,projection in projections:
        with path.open("rb") as f:
            attrs={"source":P046_ZIP,"workbook_member":P046_MEMBER,"workbook_sha256":ORIGINAL_HASHES["Table7.xlsx"],
                   "source_projection":projection,"bytes":path.stat().st_size,"sha256":hashlib.file_digest(f,"sha256").hexdigest()}
        saved.append(mirror_original(path,name,attrs,PREFIX))
    old=json.loads(p225_receipt.read_text())["files"]["PMC11339625.1.xml"]
    if old["sha256"]!=ORIGINAL_HASHES["p225.xml"] or not old["full_generation_readback_verified"]:
        raise ValueError("Unexpected earlier published P225 reference")
    readback(old["uri"]+"#"+old["generation"],(old["bytes"],old["sha256"]))
    source={"source":P225_XML,"uri":old["uri"],"generation":old["generation"],"bytes":old["bytes"],"sha256":old["sha256"],
            "full_generation_readback_verified":True,"restore":old["restore"]}
    dest.write_text(json.dumps({"P046_composition_only_original_table_projections":saved,"P225_reused_original_article":source},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("prepared_private_inputs",type=Path)
    p.add_argument("existing_p225_reference_receipt",type=Path)
    p.add_argument("public_reference_receipt",type=Path)
    a=p.parse_args()
    archive(a.prepared_private_inputs,a.existing_p225_reference_receipt,a.public_reference_receipt)
