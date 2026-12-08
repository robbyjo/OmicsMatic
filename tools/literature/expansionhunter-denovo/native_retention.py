#!/usr/bin/env python3
"""Archive the two measured-cohort comparison inputs and results and reread every retained byte."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",type=Path)
    parser.add_argument("new_or_matching_archive",type=Path)
    args=parser.parse_args()
    root=args.stage.resolve()
    datasets=("merge-human","merge-human-sensitive")
    selected=[]
    for dataset in datasets:
        inp=root/dataset
        out=root/("check-"+dataset)
        r=json.loads((out/"receipt.json").read_bytes())
        assert r["status"]=="PASS"
        selected.extend([inp/"cohort.multisample_profile.json",inp/"manifest.tsv",out/"receipt.json"])
        target=root/(dataset+"-targets.bed")
        if target.is_file():
            selected.append(target)
        for child in sorted(x for x in out.iterdir() if x.is_dir()):
            for name in ("source.tsv","java/results.tsv","java/summary.tsv","java/analysis-status.json","java/manifest.yaml","java/WARNINGS.md"):
                p=child/name
                if p.is_file():
                    selected.append(p)
    files={p.relative_to(root).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in selected}
    archive=args.new_or_matching_archive.resolve()
    archive.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    if not archive.exists():
        handle,tmp=tempfile.mkstemp(prefix="native-comparison-",suffix=".partial",dir=archive.parent)
        os.close(handle)
        try:
            with tarfile.open(tmp,"w:gz") as stream:
                for p in selected:stream.add(p,arcname=p.relative_to(root).as_posix(),recursive=False)
            os.link(tmp,archive)
        finally:
            Path(tmp).unlink(missing_ok=True)
    recovered={}
    with tarfile.open(archive,"r|gz") as stream:
        for m in stream:
            assert m.isfile() and m.name not in recovered
            with stream.extractfile(m) as f:recovered[m.name]=dict(bytes=m.size,sha256=hashlib.file_digest(f,"sha256").hexdigest())
    assert recovered==files
    record=dict(status="PASS",scientific_files=len(files),uncompressed_bytes=sum(x["bytes"] for x in files.values()),
        archive_bytes=archive.stat().st_size,archive_sha256=sha(archive),all_members_fully_reread=True,
        private_archive=str(archive).replace(str(Path.home()),"$HOME",1),
        recovery="Restore the archive on the authorized host. Each source.tsv is paired with its native results.tsv. Cohort sample labels are technical contrasts only.")
    (archive.parent/"native-members.json").write_text(json.dumps(files,indent=2)+"\n")
    (root/"NATIVE-RETENTION.json").write_text(json.dumps(record,indent=2)+"\n")
    print(len(files),"scientific files verified")
if __name__=="__main__":
    main()
