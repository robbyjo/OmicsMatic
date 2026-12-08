"""Keep upstream human study files and corresponding analytic results in the private results workspace."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile
from original_inputs import save,sha

def main(r):
    for n in ["RUNTIME","REFERENCES","INPUTS","COMPARISON","DIAGNOSTICS"]:
        assert json.loads((r/f"ORIGINAL-{n}.json").read_text())["status"]=="PASS"
    digest=json.loads((r/"ORIGINAL-COMPARISON.json").read_text())["jar_sha256"]
    root=Path.home()/".local/share/omicsmatic/study-results/re2c/original-20261208";root.mkdir(parents=True,exist_ok=True,mode=0o700)
    archive=root/("giant-"+digest[:16]+".tar.gz")
    keep=set((r/"giant").glob("*.gz"))|set((r/"cases").glob("*.tsv"))|set((r/"cases").glob("*.cor"))
    for p in (r/"direct").glob("*/original.txt"):
        if p.parent.name.startswith(("giant","partial","literal-partial","published")):keep.add(p)
    for folder in (r/"packaged").glob("*"):
        if folder.name.startswith(("giant","partial","published")):
            keep.update(folder/n for n in ["results.tsv","unreported.tsv","row-map.tsv"])
    members={str(p.relative_to(r)):sha(p) for p in sorted(keep)};assert len(members)>50
    if not archive.exists():
        temp=archive.with_suffix(".partial")
        with tarfile.open(temp,"x:gz",compresslevel=1) as t:
            for n in members:t.add(r/n,arcname=n,recursive=False)
        temp.replace(archive)
    with tarfile.open(archive) as t:
        assert len(t.getnames())==len(members) and set(t.getnames())==set(members)
        for m in t:
            with t.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==members[m.name]
    inv=archive.with_suffix(".inventory.json");save(inv,members)
    save(r/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=digest,archive="$HOME/"+str(archive.relative_to(Path.home())),archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,inventory_sha256=sha(inv),members=len(members),scope="Original public GIANT study summary-statistic releases and per-marker measured inputs, allele-aligned analyses, missing-study sensitivity, and numerical results. Full member-level checksum verification completed privately."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
