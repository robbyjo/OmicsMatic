"""Retain and read back public human locus posteriors and configuration probabilities."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import tarfile

def sha(stream):
    return hashlib.file_digest(stream,"sha256").hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("fits","comparison","archive","receipt"):
        ap.add_argument("--"+key,type=Path,required=True)
    a=ap.parse_args()
    os.umask(0o077)
    rows=json.loads(a.comparison.read_text())["results"]
    members={}
    for row in rows:
        if row["name"] in {"qtl-three-prior-inverted","qtl-perfect"}:
            continue
        case=Path(row["version"])/row["name"]
        for table in ("posterior.tsv","credible-set.tsv","count-histogram.tsv","summary.tsv","configurations.tsv","WARNINGS.md"):
            p=a.fits/case/table
            with p.open("rb") as source:
                members[(case/table).as_posix()]=dict(bytes=p.stat().st_size,sha256=sha(source))
    a.archive.parent.mkdir(parents=True,exist_ok=True)
    if not a.archive.exists():
        with a.archive.open("xb") as raw,gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0) as gz,tarfile.open(fileobj=gz,mode="w") as out:
            for name,info in sorted(members.items()):
                entry=tarfile.TarInfo(name)
                entry.size=info["bytes"]
                entry.mode=0o600
                with (a.fits/name).open("rb") as source:
                    out.addfile(entry,source)
    with tarfile.open(a.archive) as archive:
        assert len(archive.getnames())==len(members) and set(archive.getnames())==set(members)
        for name,info in members.items():
            member=archive.getmember(name)
            with archive.extractfile(member) as source:
                assert member.size==info["bytes"] and sha(source)==info["sha256"]
    with a.archive.open("rb") as source:
        archive_sha=sha(source)
    detail=a.archive.with_name(a.archive.name+".sha256.json")
    inventory=dict(sha256=archive_sha,members=members)
    if detail.exists():
        assert json.loads(detail.read_text())==inventory
    else:
        with detail.open("x") as f:json.dump(inventory,f,indent=2)
    receipt=dict(status="PASS",archive_name=a.archive.name,sha256=archive_sha,bytes=a.archive.stat().st_size,
                 members_fully_read_back=len(members),uncompressed_bytes=sum(x["bytes"] for x in members.values()),
                 scope="Native posterior, configuration and coverage tables for measured DDB1, Cardiogenics, IGAP and LDLR loci. The singular IGAP two-cause fit is labelled native-only in the comparison.",
                 restore="On the authorized host, find the archive under ~/.local/share/omicsmatic/caviar/native-loci/. Extract into a fresh directory and verify the hashes in the adjacent .sha256.json inventory.")
    a.receipt.write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    main()
