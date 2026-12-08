"""Retain source and packaged mouse observations/fit tables and reread every archive member."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile
from original_qualify import sha,save

def readback(path,members):
    result={}
    with tarfile.open(path,"r:gz") as archive:
        for entry in archive:
            assert entry.isfile() and entry.name not in result and entry.name in members
            with archive.extractfile(entry) as f:result[entry.name]=hashlib.file_digest(f,"sha256").hexdigest()
    assert members==result

def main(d):
    comp=json.loads((d/"ORIGINAL-COMPARISON.json").read_text());tag=comp["jar_sha256"][:12]
    assert comp["status"]=="PASS" and len(comp["profiles"])==6
    assert json.loads((d/"ORIGINAL-DIAGNOSTICS.json").read_text())["jar_sha256"]==comp["jar_sha256"]
    files=set()
    for group in ["tutorial","tutorial-seeded","direct","direct-seeded","smoke-p009","smoke-1.0.1","packaged-"+tag]:
        files.update((d/group).rglob("*.tsv"));files.update((d/group).rglob("*.txt") if group.startswith("tutorial") else [])
    # Only two pre-MI states need independent retention; all corresponding replayed scientific TSVs must match.
    for case in ["p009-full","release-full"]:
        f=d/"rng-replay"/case
        for tab in f.glob("*.tsv"):assert sha(tab)==sha(d/"direct-seeded"/case/tab.name)
        files.add(f/"pre-mi.json")
    for n in ["ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","PILOT-COMPARISON.json","PILOT-DIAGNOSTICS.json"]:files.add(d/n)
    members={str(p.relative_to(d)):sha(p) for p in sorted(files)}
    folder=Path.home()/".local/share/omicsmatic/tissue/original";folder.mkdir(mode=0o700,parents=True,exist_ok=True)
    archive=folder/("cortex-"+tag+".tar.gz")
    if not archive.exists():
        tmp=archive.with_suffix(".partial")
        with tarfile.open(tmp,"x:gz",compresslevel=6) as z:
            for name in members:z.add(d/name,arcname=name,recursive=False)
        readback(tmp,members);tmp.chmod(0o600);os.link(tmp,archive);tmp.unlink()
    readback(archive,members)
    inventory=archive.with_name(archive.name+".sha256.json");save(inventory,members)
    summary=dict(status="PASS",species="Mus musculus",jar_sha256=comp["jar_sha256"],archive="$HOME/.local/share/omicsmatic/tissue/original/"+archive.name,
        archive_sha256=sha(archive),bytes=archive.stat().st_size,member_count=len(members),all_member_bytes_reread=True,inventory_sha256=sha(inventory),
        scope="Source and packaged mouse expression, ten-fold predictions, adjacency graphs, uncertainty, intervals, MI tests and verified pre-MI MT19937 states. Software validation logs and redundant replay copies are disposable.")
    save(d/"ORIGINAL-RETENTION.json",summary)
if __name__=="__main__":main(Path(sys.argv[1]))
