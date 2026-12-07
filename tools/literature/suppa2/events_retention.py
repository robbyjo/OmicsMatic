#!/usr/bin/env python3
"""Retain one canonical set of scientific chromosome 19 annotations after complete comparison."""
import argparse
import hashlib
import json
import os
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ("products","comparison","store","out"):
        ap.add_argument("--"+field,required=True,type=Path)
    args=ap.parse_args()
    check=json.loads(args.comparison.read_bytes())
    assert check["status"]=="PASS" and check["jar_sha256"] and check["matched_event_or_isoform_rows"]==80828
    files={}
    for row in check["comparisons"]:
        member=row["profile"]+"/"+row["table"]
        files[member]=row["java_sha256"]
        if "track" in row:
            files[str(Path(member).with_suffix(".gtf"))]=row["track"]["java_sha256"]
    assert len(files)==44
    sizes={name:(args.products/name).stat().st_size for name in files}
    for name,sha in files.items(): assert digest(args.products/name)==sha
    args.store.mkdir(parents=True,exist_ok=True,mode=0o700)
    prefix="human-chr19-events-"+check["jar_sha256"][:12]
    dest=args.store/(prefix+".tar.gz")
    with TemporaryDirectory(dir=args.store) as tmp:
        if not dest.exists():
            draft=Path(tmp)/(prefix+".tar.gz")
            with tarfile.open(draft,"w:gz",compresslevel=6) as bundle:
                for name in sorted(files):bundle.add(args.products/name,arcname=name,recursive=False)
            draft.chmod(0o600)
            os.link(draft,dest)
    with tarfile.open(dest) as bundle:
        assert set(bundle.getnames())==set(files) and len(bundle.getmembers())==len(files)
        for entry in bundle.getmembers():
            assert entry.isfile() and entry.size==sizes[entry.name]
            with bundle.extractfile(entry) as f:
                assert hashlib.file_digest(f,"sha256").hexdigest()==files[entry.name]
    receipt=dict(status="PASS",complete_member_readback=True,files=len(files),uncompressed_bytes=sum(sizes.values()),
                 archive_bytes=dest.stat().st_size,archive_sha256=digest(dest),
                 scope="One retained set of human event and isoform definitions and track exons across five profiles. Duplicate validation runs are reproducible from the checked annotation and released software.")
    args.out.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))

if __name__=="__main__":
    main()
