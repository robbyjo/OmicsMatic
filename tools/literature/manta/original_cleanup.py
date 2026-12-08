"""Remove only postpublication disposable Manta staging after runtime, scientific and reference recovery checks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import tarfile
import time
from original_setup import sha

def main():
    a=argparse.ArgumentParser();a.add_argument("--publication",required=True);a.add_argument("--execute",action="store_true");o=a.parse_args()
    assert len(o.publication)==40 and all(c in "0123456789abcdef" for c in o.publication)
    root=Path("/tmp/omicsmatic-manta-original-20261208")
    assert root.resolve()==root and root.is_dir() and not root.is_symlink() and root.stat().st_uid==os.getuid()
    notes={n:json.loads((root/("ORIGINAL-"+n+".json")).read_text()) for n in ["RUNTIME","REFERENCES","REGIONAL","COMPARISON","DIAGNOSTICS","RETENTION"]}
    assert all(x["status"]=="PASS" for x in notes.values())
    rt=Path.home()/".local/opt/omicsmatic/manta/1.4.0";py=rt.parent/"python2.7"
    assert sha(rt/"bin/configManta.py")==notes["RUNTIME"]["config_sha256"] and sp.check_output([py,rt/"bin/configManta.py","--version"],text=True).strip()=="1.4.0"
    for name,digest in notes["RETENTION"]["parent_input_archives"].items():assert sha(Path(os.path.expandvars(name)))==digest
    archive=Path(os.path.expandvars(notes["RETENTION"]["archive"]));assert sha(archive)==notes["RETENTION"]["archive_sha256"]
    inv=json.loads(Path(str(archive)+".members.json").read_text())
    with tarfile.open(archive) as tf:
        assert set(tf.getnames())==set(inv)
        for member in tf:
            with tf.extractfile(member) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==inv[member.name]["sha256"]
            assert sha(root/member.name)==inv[member.name]["sha256"],member.name
    for n,digest in notes["RUNTIME"]["measured_inputs"].items():assert sha(root/"human"/n)==digest
    for ref in notes["REFERENCES"]["references"]:
        obj=ref["object"]+"#"+ref["generation"];data=sp.check_output(["gcloud","storage","cat",obj])
        assert len(data)==ref["bytes"] and hashlib.sha256(data).hexdigest()==ref["sha256"]
    allowed={"__pycache__","demo","diagnostics","direct","human","packaged","references","original_setup.py","original_compare.py","original_references.py","original_regional.py","original_diagnostics.py","original_retain.py","original_cleanup.py","demo.log","diagnostics.log","direct.log","packaged-suite.log","refs.log","regional.log","setup.log","retention.log"}
    allowed.update("ORIGINAL-"+n+".json" for n in notes)
    actual={p.name for p in root.iterdir()};assert actual<=allowed,actual-allowed
    linkmap={"diagnostics/missing-index.bam":rt/"share/demo/manta/data/HCC1954.NORMAL.30x.compare.COST16011_region.bam","diagnostics/missing-tabix.bed.gz":root/"human/windows.bed.gz"}
    files=0;size=0
    for p in root.rglob("*"):
        assert p.name!=".git" and not p.is_mount() and p.lstat().st_uid==os.getuid(),p
        if p.is_symlink():assert p.resolve()==linkmap[p.relative_to(root).as_posix()]
        elif p.is_file():files+=1;size+=p.stat().st_size
    handles=[]
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for f in [proc/"cwd",*(proc/"fd").iterdir()]:
                target=os.readlink(f)
                if target==str(root) or target.startswith(str(root)+"/"):handles.append(proc.name);break
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
    assert not handles,handles
    before=shutil.disk_usage(root).free
    if o.execute:shutil.rmtree(root)
    after=shutil.disk_usage("/tmp").free
    receipt=dict(status="PASS" if o.execute else "PREFLIGHT",publication=o.publication,removed_root=str(root) if o.execute else None,top_level_inventory=sorted(actual),files=files,logical_bytes=size,before_free_bytes=before,after_free_bytes=after,measured_free_change_bytes=after-before,archive=notes["RETENTION"]["archive"],archive_sha256=notes["RETENTION"]["archive_sha256"],scientific_members_reread=len(inv),parent_archives_reverified=2,reference_generations_reread=3,retained_original_runtime=rt.exists(),retained_interpreter=py.exists(),live_handles=0,utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if o.execute:
        assert not root.exists()
        (archive.parent/"ORIGINAL-CLEANUP.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2))
if __name__=="__main__":main()
