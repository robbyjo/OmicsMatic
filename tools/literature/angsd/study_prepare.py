"""Restore the previously verified Shimao public study BAMs and their original archive header metadata privately."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tarfile

ARCHIVE_SHA="43f238ed6bfb4f01255f1e685c44beba2f6ef22320c0a82a59712323cb2af151"
SMALL={"HRR1941582","HRR1941633","HRR1941643"}

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def restore(stage,archive,manifest):
    assert digest(archive)==ARCHIVE_SHA
    members=json.loads(manifest.read_bytes())
    selected={k for k in members if k.startswith("prefixes/P071/") and k.endswith(".json")}
    selected.update("whole/"+name+".bam" for name in SMALL)
    assert len(selected)==166
    seen=set()
    with tarfile.open(archive,"r|gz") as source:
        for item in source:
            if item.name not in selected:continue
            assert item.name not in seen and item.isfile()
            dest=stage/"prior"/item.name;dest.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
            if not dest.exists():
                with source.extractfile(item) as inp,dest.open("xb") as out:shutil.copyfileobj(inp,out)
            assert [dest.stat().st_size,digest(dest)]==members[item.name]
            seen.add(item.name)
    assert seen==selected

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("stage","archive","manifest"):p.add_argument(name,type=Path)
    a=p.parse_args();restore(a.stage,a.archive,a.manifest)
