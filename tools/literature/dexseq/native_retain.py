"""Preserve the real public-study statistics privately and verify every archive member before validation cleanup."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tarfile

MEMBERS=("airway/fractions.tsv","airway/usage.tsv","pasilla-standard/gene-qvalues.tsv","pasilla-covariate/gene-qvalues.tsv")

def retain(run, dest, receipt):
    dest.parent.mkdir(parents=True,exist_ok=True)
    files={}
    for name in MEMBERS:
        p=run/name
        with p.open("rb") as f:
            files[name]={"sha256":hashlib.file_digest(f,"sha256").hexdigest(),"bytes":p.stat().st_size}
    if not dest.exists():
        with dest.open("xb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as compressed:
            with tarfile.open(fileobj=compressed,mode="w") as archive:
                for name,item in files.items():
                    info=tarfile.TarInfo(name);info.size=item["bytes"];info.mode=0o600
                    with (run/name).open("rb") as f:
                        archive.addfile(info,f)
        dest.chmod(0o600)
    with tarfile.open(dest,"r:gz") as archive:
        assert archive.getnames()==list(MEMBERS)
        for name,item in files.items():
            assert archive.getmember(name).size==item["bytes"]
            with archive.extractfile(name) as f:
                assert hashlib.file_digest(f,"sha256").hexdigest()==item["sha256"]
    with dest.open("rb") as f:
        archive_hash=hashlib.file_digest(f,"sha256").hexdigest()
    receipt.write_text(json.dumps(dict(status="PASS",archive=str(dest),archive_sha256=archive_hash,bytes=dest.stat().st_size,
        members=files,member_full_readback=True,recovery="On the authorized Linux host, verify the archive SHA-256, then extract the four listed tables to a new directory."),indent=2)+"\n")
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("run","archive","receipt"):
        ap.add_argument(k,type=Path)
    a=ap.parse_args();retain(a.run,a.archive,a.receipt)
