"""Guard the dedicated DELLY staging retirement after publication; emit the post-removal receipt outside the deleted tree."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import tarfile
import time

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    a=argparse.ArgumentParser();a.add_argument("--publication",required=True);a.add_argument("--execute",action="store_true");o=a.parse_args()
    assert len(o.publication)==40 and all(c in "0123456789abcdef" for c in o.publication)
    root=Path("/tmp/omicsmatic-delly-original-20261208")
    assert root.resolve()==root and root.is_dir() and not root.is_symlink() and root.stat().st_uid==os.getuid()
    notes={n:json.loads((root/("ORIGINAL-"+n+".json")).read_text()) for n in ["RUNTIME","REFERENCES","INPUTS","COMPARISON","CONTROLS","EXTENDED","PUBLICATION","RETENTION","FILTER-PREFLIGHT","FILTER-RETENTION"]}
    for data in notes.values():assert data["status"]=="PASS"
    runtime=Path.home()/".local/opt/omicsmatic/delly/0.7.6/bin/delly";assert sha(runtime)==notes["RUNTIME"]["binary_sha256"]
    preserved=Path(os.path.expandvars(notes["RETENTION"]["archive"]));assert sha(preserved)==notes["RETENTION"]["sha256"]
    inventory=json.loads(Path(str(preserved)+".members.json").read_text())
    with tarfile.open(preserved) as tf:
        assert set(tf.getnames())==set(inventory)
        for m in tf:
            with tf.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==inventory[m.name]["sha256"]
            assert sha(root/m.name)==inventory[m.name]["sha256"],m.name
    supplement=Path(os.path.expandvars(notes["FILTER-RETENTION"]["archive"]))
    assert sha(supplement)==notes["FILTER-RETENTION"]["sha256"]
    supplement_members=json.loads(Path(str(supplement)+".members.json").read_text())
    with tarfile.open(supplement) as tf:
        assert set(tf.getnames())==set(supplement_members)
        for member in tf:
            with tf.extractfile(member) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==supplement_members[member.name]["sha256"]
            assert sha(root/member.name)==supplement_members[member.name]["sha256"],member.name
    for ref in notes["REFERENCES"]["reusable_references"]:
        url=ref["object"]+"#"+ref["generation"];b=sp.check_output(["gcloud","storage","cat",url])
        assert len(b)==ref["bytes"] and hashlib.sha256(b).hexdigest()==ref["sha256"]
    names={"source","direct","human","extended","references","packaged","additional","publication","__pycache__","original_inputs.py","original_extended.py","original_benchmark.py","original_references.py","original_controls.py","original_extended_compare.py","original_publication.py","original_retain.py","original_cleanup.py","extended-benchmark.log","direct-suite.log","reference-custody.log","package-suite.log","additional-suite.log","extended-suite.log","final-suite.log","retention.log"}
    names.update("ORIGINAL-"+k+".json" for k in notes)
    names.update({"filter-compatibility","original_filter_preflight.py","guarded-suite.log"})
    assert set(p.name for p in root.iterdir())<=names,[p.name for p in root.iterdir() if p.name not in names]
    links=[];logical=0;files=0
    for p in root.rglob("*"):
        assert p.lstat().st_uid==os.getuid()
        assert p.name!=".git" and not p.is_mount(),p
        if p.is_symlink():
            assert p.parent==root/"extended/human" and p.name.endswith("_phased_possorted_bam.bam.bai") and p.resolve().parent==root/"human";links.append(str(p.relative_to(root)))
        elif p.is_file():logical+=p.stat().st_size;files+=1
    live=[]
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for handle in [proc/"cwd",*(proc/"fd").iterdir()]:
                v=os.readlink(handle)
                if v==str(root) or v.startswith(str(root)+"/"):live.append(proc.name);break
        except (FileNotFoundError,PermissionError):continue
    assert not live,live
    top=sorted(p.name for p in root.iterdir());before=shutil.disk_usage(root).free
    if o.execute:shutil.rmtree(root)
    after=shutil.disk_usage("/tmp").free
    report=dict(status="PASS" if o.execute else "PREFLIGHT",publication=o.publication,removed_root=str(root) if o.execute else None,top_level_allowlist=top,files=files,logical_bytes=logical,before_free_bytes=before,after_free_bytes=after,measured_free_change_bytes=after-before,verified_internal_symlinks=links,preserved_archive=notes["RETENTION"]["archive"],archive_sha256=notes["RETENTION"]["sha256"],archive_members_verified=len(inventory),runtime_retained=runtime.is_file(),immutable_reference_generations_reread=len(notes["REFERENCES"]["reusable_references"]),active_open_handles=0,utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if o.execute:
        assert not root.exists()
        report.update(supplemental_archive=notes["FILTER-RETENTION"]["archive"],supplemental_archive_sha256=notes["FILTER-RETENTION"]["sha256"],supplemental_members_reread=len(supplement_members))
        dest=preserved.parent/"ORIGINAL-CLEANUP.json";dest.write_text(json.dumps(report,indent=2)+"\n");print(dest,report["logical_bytes"],report["measured_free_change_bytes"])
    else:print(json.dumps(report,indent=2))
if __name__=="__main__":main()
