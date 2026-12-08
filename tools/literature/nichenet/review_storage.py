"""Privately retain the exact publication tables, panel inputs and scientific outputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def retain(root, dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    source=json.loads((root/"REVIEW-PUBLICATION-SOURCES.json").read_text())
    files={root/"refs"/r["name"] for r in source["files"]}
    assert all(checksum(root/"refs"/r["name"])==r["sha256"] for r in source["files"])
    files.update(p for p in (root/"analysis").rglob("*") if p.is_file() and p.suffix!=".log")
    files.update(root.glob("review_*.py"))
    files.update(root.glob("review_*.R"))
    files.update(root.glob("REVIEW-*.json"))
    files.discard(root/"REVIEW-RETENTION.json")
    assert sum(p.name=="manifest.yaml" for p in files)==15
    names={p.relative_to(root).as_posix():checksum(p) for p in files}
    archive=dest/"method-publication-validation.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as f:
            temp=Path(f.name)
        try:
            with tarfile.open(temp,"w:gz",compresslevel=2) as t:
                for name in sorted(names): t.add(root/name,arcname=name,recursive=False)
            os.link(temp,archive)
        finally:
            temp.unlink(missing_ok=True)
    with tarfile.open(archive,"r|gz") as t:
        observed={m.name:hashlib.file_digest(t.extractfile(m),"sha256").hexdigest() for m in t}
    assert observed==names
    h=checksum(archive)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=h,members=names),indent=2)+"\n")
    report=dict(status="PASS",members=len(names),archive_bytes=archive.stat().st_size,
                logical_bytes=sum(p.stat().st_size for p in files),archive_sha256=h,
                complete_member_readback=True,public_reference_receipt="REVIEW-REFERENCES.json",
                restore_directory="~/.local/share/omicsmatic/study-results/nichenet/method-publication-20261208",
                archive_filename=archive.name)
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    p.add_argument("destination",type=Path)
    args=p.parse_args()
    retain(args.stage.resolve(),args.destination.expanduser().resolve())
