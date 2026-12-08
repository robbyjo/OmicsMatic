"""Preserve per-example scientific outputs on the authorized host and verify every member."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def verify(archive,expected):
    actual={}
    with tarfile.open(archive,"r|gz") as tar:
        for member in tar:
            assert member.isfile() and member.name not in actual
            with tar.extractfile(member) as f:
                actual[member.name]={"bytes":member.size,"sha256":hashlib.file_digest(f,"sha256").hexdigest()}
    assert actual==expected

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    parser.add_argument("dest",type=Path)
    args=parser.parse_args()
    os.umask(0o077)
    root=args.root.resolve()
    selected=sorted([f for f in (root/"renders").iterdir() if f.suffix in (".svg",".tsv")]
        +list((root/"comparison").glob("*/*.tsv"))+[root/"comparison/case-results.json"])
    assert sum(f.suffix==".svg" for f in selected)==13
    assert len(list((root/"comparison").glob("*-graph/nodes.tsv")))==13
    assert len(list((root/"comparison").glob("*/alleles.tsv")))==26
    args.dest.mkdir(parents=True,exist_ok=False)
    archive=args.dest/"tagged-human-examples.tar.gz"
    inventory={}
    with tarfile.open(archive,"x:gz") as tar:
        for f in selected:
            assert f.is_file() and not f.is_symlink() and f.resolve().is_relative_to(root)
            name=f.relative_to(root).as_posix()
            inventory[name]={"bytes":f.stat().st_size,"sha256":digest(f)}
            tar.add(f,arcname=name,recursive=False)
    verify(archive,inventory)
    members=args.dest/"members.json"
    members.write_text(json.dumps(inventory,indent=2)+"\n")
    print(json.dumps(dict(status="PASS",private_archive=str(archive),archive_bytes=archive.stat().st_size,
        archive_sha256=digest(archive),members=str(members),members_sha256=digest(members),files=len(inventory),
        total_member_bytes=sum(v["bytes"] for v in inventory.values()),
        restore="On the authorized host, compare both file hashes, verify every tar member against members.json, then extract into a new private directory. Restore the tagged input data and original figures using ORIGINAL-REFERENCES.json.")))

if __name__=="__main__":
    main()
