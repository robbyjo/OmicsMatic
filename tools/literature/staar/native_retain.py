"""Preserve measured GEUVADIS expression and detection results, with complete local readback."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import tarfile


def digest(stream):
    return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("oracle","results","archive","audit"):
        parser.add_argument("--"+k,type=Path,required=True)
    a=parser.parse_args()
    with (a.oracle/"cases.tsv").open() as f:
        cases=[r["case"] for r in csv.DictReader(f,delimiter="\t") if r["model"]!="mixed"]
    names={c+"/"+f for c in cases for f in ["omnibus.tsv","components.tsv"]}
    a.archive.parent.mkdir(parents=True,exist_ok=True)
    members={}
    for n in sorted(names):
        f=a.results/n
        with f.open("rb") as fh:
            members[n]={"bytes":f.stat().st_size,"sha256":digest(fh)}
    if not a.archive.exists():
        with a.archive.open("xb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as gz:
            with tarfile.open(fileobj=gz,mode="w") as t:
                for n,stat in members.items():
                    info=tarfile.TarInfo(n);info.size=stat["bytes"];info.mode=0o600
                    with (a.results/n).open("rb") as source:
                        t.addfile(info,source)
    with tarfile.open(a.archive) as t:
        assert set(t.getnames())==names
        for n,stat in members.items():
            assert digest(t.extractfile(n))==stat["sha256"]
    with a.archive.open("rb") as f:
        sha=digest(f)
    receipt=dict(status="PASS",archive=str(a.archive),archive_sha256=sha,members=members,full_readback=True)
    private=a.archive.with_suffix(".receipt.json")
    if private.exists():
        assert json.loads(private.read_text())==receipt
    else:
        private.write_text(json.dumps(receipt,indent=2)+"\n")
    audit=dict(status="PASS",archive_bytes=a.archive.stat().st_size,uncompressed_bytes=sum(s["bytes"] for s in members.values()),
               retained_tables=len(names),measured_model_combinations=len(cases),full_readback=True,
               contents="Measured public Gaussian expression and binary detection association results for both cutoffs and annotation choices, stored privately on the authorized host.")
    a.audit.write_text(json.dumps(audit,indent=2)+"\n")


if __name__=="__main__":
    main()
