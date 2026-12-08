"""Preserve measured mouse prediction inputs, scientific outputs and their private inventory."""
import hashlib
import json
import os
from pathlib import Path
import sys
import tarfile
from original_references import sha,save

def readback(archive,members):
    checked={}
    with tarfile.open(archive,"r:gz") as t:
        for m in t:
            if not m.isfile() or m.name in checked or m.name not in members:raise ValueError("Unexpected member")
            with t.extractfile(m) as s:checked[m.name]=hashlib.file_digest(s,"sha256").hexdigest()
    assert checked==members

def main(d):
    result=json.loads((d/"ORIGINAL-COMPARISON.json").read_text());digest=result["jar_sha256"];tag=digest[:12]
    qualified=d/("packaged-"+tag);diags=d/("diagnostics-"+tag)
    assert len(result["profiles"])==8 and result["status"]=="PASS"
    assert json.loads((d/"ORIGINAL-DIAGNOSTICS.json").read_text())["jar_sha256"]==digest
    files=set()
    files.update(d/"tutorial"/n for n in ["spatial.tsv.gz","reference.tsv.gz","small-spatial.tsv.gz","small-reference.tsv.gz","pilot-sparse-reference.tsv.gz","held.txt","novel.txt","notebook-order.tsv"])
    for profile in result["profiles"]:
        files.update((d/"direct"/profile).glob("*.tsv"));files.update((qualified/profile).glob("*.tsv"))
    files.update(d/n for n in ["ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-TUTORIAL.json","ORIGINAL-PILOT.json"])
    for n in ["rng.json","direct-rng.tsv","advanced-numpy-state/predictions.tsv","advanced-numpy-state/metrics.tsv","advanced-numpy-state/run-summary.tsv","advanced-numpy-state/diagnostics.tsv"]:files.add(diags/n)
    for n in ["shared-predict","undefined-correlation"]:files.update((diags/n).glob("*.tsv"))
    members={str(p.relative_to(d)):sha(p) for p in sorted(files)}
    target=Path.home()/".local/share/omicsmatic/spage/tutorial";target.mkdir(mode=0o700,parents=True,exist_ok=True)
    archive=target/("mouse-atlas-"+tag+".tar.gz")
    if not archive.exists():
        tmp=target/(archive.name+".partial")
        with tarfile.open(tmp,"x:gz",compresslevel=6) as t:
            for n in members:t.add(d/n,arcname=n,recursive=False)
        readback(tmp,members);os.chmod(tmp,0o600);os.link(tmp,archive);tmp.unlink()
    readback(archive,members);manifest=target/(archive.name+".sha256.json");save(manifest,members)
    save(d/"ORIGINAL-RETENTION.json",dict(status="PASS",jar_sha256=digest,archive="$HOME/.local/share/omicsmatic/spage/tutorial/"+archive.name,
        sha256=sha(archive),bytes=archive.stat().st_size,members=len(members),all_member_bytes_reread=True,
        manifest_sha256=sha(manifest),references="ORIGINAL-REFERENCES.json",species="Mus musculus",
        scope="Normalized measured expression and inputs, unrounded predictions, held-out correlations, neighbor support and MT19937 replay."))
if __name__=="__main__":main(Path(sys.argv[1]))
