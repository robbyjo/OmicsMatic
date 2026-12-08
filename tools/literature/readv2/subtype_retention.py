"""Retain the exact published human result sheet and package comparison on the authorized research host."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile
from subtype_publication import WORKBOOK, sha


def main(stage, dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    result=json.loads((stage/"SUBTYPE-PUBLICATION.json").read_bytes())
    inputs=[WORKBOOK,"measured-summary.tsv","classifier-output.tsv","SUBTYPE-PUBLICATION.json",
            "Readv2PublishedResults.java","subtype_publication.py","subtype_retention.py"]
    inventory={n:sha(stage/n) for n in inputs}
    target=dest/("rivollat-"+result["package_sha256"][:16]+".tar.gz")
    if not target.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as tmp:
            staging=Path(tmp.name)
        try:
            with tarfile.open(staging,"w:gz",compresslevel=3) as tar:
                for name in sorted(inventory):tar.add(stage/name,arcname=name,recursive=False)
            os.link(staging,target)
        finally:
            staging.unlink(missing_ok=True)
    with tarfile.open(target,"r|gz") as tar:
        restored={m.name:hashlib.file_digest(tar.extractfile(m),"sha256").hexdigest() for m in tar}
    assert restored==inventory
    index=target.with_suffix(".members.json")
    data=dict(archive_sha256=sha(target),member_sha256=inventory)
    if not index.exists():index.write_text(json.dumps(data,indent=2)+"\n")
    assert data==json.loads(index.read_bytes())
    doc=dict(status="PASS",archive=str(target),archive_bytes=target.stat().st_size,archive_sha256=data["archive_sha256"],
             member_inventory=str(index),member_inventory_sha256=sha(index),members=len(inventory),all_members_fully_read=True,
             source_workbook_sha256=inventory[WORKBOOK],package_sha256=result["package_sha256"],
             restore="Verify the private archive and inventory SHA-256, extract into a new directory, and compare each member with the adjacent verified inventory. The release supplement URL in SUBTYPE-PUBLICATION.json is the public recovery source for the original workbook.")
    (stage/"SUBTYPE-RETENTION.json").write_text(json.dumps(doc,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    p.add_argument("destination",type=Path)
    args=p.parse_args()
    main(args.stage.resolve(),args.destination.expanduser())
