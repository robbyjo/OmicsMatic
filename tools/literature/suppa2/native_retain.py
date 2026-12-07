"""Retain unmodified GEUVADIS event/isoform results on the authorized private host."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import tarfile

def digest(f):
    return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ("products","comparison","archive","receipt"):parser.add_argument("--"+n,type=Path,required=True)
    a=parser.parse_args();os.umask(0o077)
    doc=json.loads(a.comparison.read_bytes())
    assert doc["status"]=="PASS" and doc["matrix"]["rows"]>0
    names=["matrix/expression.tsv","matrix/transcript-ids.tsv","event/events.psi","event/events.tpm",
           "threshold/events.psi","threshold/events.tpm","isoform/isoforms.psi"]
    info={}
    for n in names:
        file=a.products/n
        with file.open("rb") as f:info[n]=dict(size=file.stat().st_size,sha256=digest(f))
    a.archive.parent.mkdir(parents=True,exist_ok=True)
    if not a.archive.exists():
        with a.archive.open("xb") as raw,gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as gz,tarfile.open(fileobj=gz,mode="w") as tar:
            for n,item in sorted(info.items()):
                member=tarfile.TarInfo(n);member.size=item["size"];member.mode=0o600
                with (a.products/n).open("rb") as f:tar.addfile(member,f)
    with tarfile.open(a.archive) as tar:
        assert sorted(tar.getnames())==sorted(names)
        for n,item in info.items():
            assert tar.getmember(n).size==item["size"]
            with tar.extractfile(n) as f:assert digest(f)==item["sha256"]
    with a.archive.open("rb") as f:sha=digest(f)
    inventory=a.archive.with_name(a.archive.name+".sha256.json")
    record=dict(sha256=sha,member_inventory=info)
    if inventory.exists():assert json.loads(inventory.read_bytes())==record
    else:
        with inventory.open("x") as f:json.dump(record,f,indent=2)
    a.receipt.write_text(json.dumps(dict(status="PASS",jar_sha256=doc["jar_sha256"],archive_name=a.archive.name,archive_sha256=sha,archive_bytes=a.archive.stat().st_size,
        uncompressed_bytes=sum(v["size"] for v in info.values()),members_fully_read_back=len(info),coverage="Full six-sample measured TPM matrix and identifiers, chromosome 17 event/isoform PSI and total expression for both unmodified expression profiles.",
        restore="On the authorized host use ~/.local/share/omicsmatic/suppa2/geuvadis/. Extract into a fresh directory and verify every member against the adjacent .sha256.json inventory."),indent=2)+"\n")
if __name__=="__main__":main()
