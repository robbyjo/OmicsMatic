"""Keep the unique per-read human numerical tables on the authorized host and reread every member."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile
import tempfile
import os

def digest(f):
    h=hashlib.sha256()
    for chunk in iter(lambda:f.read(1<<20),b""): h.update(chunk)
    return h.hexdigest()

def retain(work,archive_dir,receipt):
    report=json.loads((work/"PER-READ-COMPARISON.json").read_bytes())
    profiles=report["profiles"]
    files={}; aliases={}
    for name,stats in profiles.items():
        for mode in ("source","strict"):
            p=work/(name+"-"+mode)/"reads.tsv"
            with p.open("rb") as stream:h=digest(stream)
            assert h==stats[mode]["sha256"]
            aliases[p.parent.name]=h
            files[h]=p
    archive_dir.mkdir(mode=0o700,parents=True,exist_ok=True)
    final=archive_dir/("per-read-"+report["jar_sha256"][:16]+".tar.gz")
    if final.exists():raise FileExistsError(final)
    with tempfile.TemporaryDirectory(dir=archive_dir) as tmp:
        partial=Path(tmp)/"tables.tar.gz"
        with tarfile.open(partial,"w:gz") as tar:
            for h,p in sorted(files.items()):tar.add(p,arcname=h+".tsv",recursive=False)
        with tarfile.open(partial,"r:gz") as tar:
            assert sorted(tar.getnames())==sorted(h+".tsv" for h in files)
            for member in tar:
                with tar.extractfile(member) as f:assert digest(f)==member.name[:-4]
        os.chmod(partial,0o600)
        os.link(partial,final)
    with final.open("rb") as f: archive_sha=digest(f)
    out=dict(status="PASS",jar_sha256=report["jar_sha256"],unique_scientific_tables=len(files),
             archived_bytes=final.stat().st_size,archive_sha256=archive_sha,profiles=aliases,
             private_archive="$HOME/"+str(final.relative_to(Path.home())),all_members_reread=True,
             notes="Includes measured human per-read rows; profiles with identical checksums reuse one stored member. Direct original and strict oracle equality is recorded in PER-READ-COMPARISON.json.")
    receipt.write_text(json.dumps(out,indent=2)+"\n")
    print(len(files),final.stat().st_size,archive_sha)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("work","archive_dir","receipt"):p.add_argument(n,type=Path)
    a=p.parse_args();retain(a.work,a.archive_dir,a.receipt)
