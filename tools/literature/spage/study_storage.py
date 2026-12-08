"""Privately archive the genuine study inputs and scientific outputs; retire only a verified, idle feature stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

STAGE=Path("/tmp/omicsmatic-spage-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/spage/study-v1"
ARCHIVE="P009-SpaGE-study.tar.gz"


def hash_stream(stream):
    h=hashlib.sha256()
    for chunk in iter(lambda:stream.read(2<<20),b""):
        h.update(chunk)
    return h.hexdigest()


def sha(path):
    with path.open("rb") as f:
        return hash_stream(f)


def save(path, obj):
    path.write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")


def check_refs():
    import requests
    from urllib.parse import quote
    refs=json.loads((STAGE/"STUDY-REFERENCES.json").read_bytes())["objects"]
    assert len(refs)==11 and all(r["complete_generation_readback"] for r in refs)
    key=requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",headers={"Metadata-Flavor":"Google"},timeout=10)
    key.raise_for_status()
    session=requests.Session();session.headers["Authorization"]="Bearer "+key.json()["access_token"]
    for r in refs:
        uri=r["uri"]
        p=STAGE/r["local"]
        assert sha(p)==r["sha256"] and p.stat().st_size==r["bytes"]
        bucket,obj=uri.removeprefix("gs://").split("/",1)
        url="https://storage.googleapis.com/storage/v1/b/"+bucket+"/o/"+quote(obj,safe="")
        with session.get(url,params={"alt":"media","generation":r["generation"]},stream=True,timeout=90) as res:
            res.raise_for_status()
            assert hash_stream(res.raw)==r["sha256"]


def select():
    check_refs()
    keep=set(STAGE.glob("study_*.py")) | set(STAGE.glob("STUDY-*.json"))
    assert not (STAGE/"STUDY-PRIVATE-RETENTION.json").exists()
    for name in ("source","pkg"):
        keep.update(p for p in (STAGE/"refs"/name).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    keep.update(STAGE/"refs"/name for name in ("P009.xml","PMC11798877.1.xml","squidpy-1.2.3-build.py","dulken.json"))
    analysis=STAGE/"analysis"
    keep.update(analysis.glob("samples-*.json"))
    keep.update(analysis/name for name in ("method-environment.txt","initial-range-extraction.log","initial-extraction.py"))
    for label in ("T-cell","OPC"):
        part=analysis/label
        keep.update(p for p in part.iterdir() if p.is_file())
        keep.update(p for p in (part/"qualified").rglob("*")
                    if p.is_file() and (p.suffix in (".tsv",".yaml",".json",".gz") or p.name.endswith(".command.log")))
    for name in ("STUDY-PUBLISHED.json","STUDY-SENSITIVITY.json","STUDY-PACKAGE.json","STUDY-TISSUE.json"):
        assert json.loads((STAGE/name).read_bytes())["status"]=="PASS"
    assert all(x.is_file() and not x.is_symlink() for x in keep)
    return sorted(keep)


def snapshot():
    entries=list(STAGE.rglob("*"))
    for p in entries:
        assert p.lstat().st_uid==os.getuid() and not p.is_mount()
        # A local wheel environment can contain /usr/bin/python links. Remove the link only.
        if p.is_symlink():assert (STAGE/"method-env") in p.parents
    return {str(p.relative_to(STAGE)):[p.lstat().st_size,p.lstat().st_mtime_ns,os.readlink(p) if p.is_symlink() else ""]
            for p in entries if p.is_file() or p.is_symlink()}


def verify():
    members=json.loads((STORE/"members.json").read_bytes())
    seen=set()
    with tarfile.open(STORE/ARCHIVE,"r|gz") as t:
        for member in t:
            assert member.isfile() and member.name not in seen and member.size==members[member.name][0]
            assert hash_stream(t.extractfile(member))==members[member.name][1]
            seen.add(member.name)
    assert seen==set(members)
    return members


def retain():
    os.umask(0o077)
    STORE.mkdir(mode=0o700,parents=True,exist_ok=True)
    assert not (STORE/ARCHIVE).exists()
    members={}
    with tarfile.open(STORE/ARCHIVE,"x:gz",compresslevel=1) as t:
        for p in select():
            key=str(p.relative_to(STAGE))
            members[key]=[p.stat().st_size,sha(p)]
            t.add(p,arcname=key,recursive=False)
    save(STORE/"members.json",members)
    assert verify()==members
    report=dict(status="PASS",private_host_recovery="~/.local/share/omicsmatic/spage/study-v1/",
                archive=ARCHIVE,archive_bytes=(STORE/ARCHIVE).stat().st_size,archive_sha256=sha(STORE/ARCHIVE),
                inventory="members.json",inventory_sha256=sha(STORE/"members.json"),member_count=len(members),
                member_bytes=sum(v[0] for v in members.values()),full_member_sha256_readback=True,
                scope="P009 mouse clock source and published models, complete preprocessing and original/native scientific comparison outputs. The six original expression slices and supplement can be restored by immutable GCS generation.",
                restore="On the authorized host verify the archive and inventory digests, extract in a private fresh directory and verify all members. Restore the eleven immutable reusable study objects in STUDY-REFERENCES.json at their listed relative paths.")
    save(STORE/"STUDY-PRIVATE-RETENTION.json",report)
    shutil.copy2(STORE/"STUDY-PRIVATE-RETENTION.json",STAGE/"STUDY-PRIVATE-RETENTION.json")
    shutil.copy2(STAGE/"study_storage.py",STORE/"study_storage.py")
    save(STORE/"snapshot.json",snapshot())


def cleanup(commit):
    assert len(commit)==40 and all(c in "0123456789abcdef" for c in commit)
    assert STAGE==STAGE.resolve() and STAGE.parent==Path("/tmp") and STAGE.stat().st_uid==os.getuid()
    check_refs()
    members=verify()
    receipt=json.loads((STORE/"STUDY-PRIVATE-RETENTION.json").read_bytes())
    assert sha(STORE/ARCHIVE)==receipt["archive_sha256"] and sha(STORE/"members.json")==receipt["inventory_sha256"]
    items=snapshot()
    assert items==json.loads((STORE/"snapshot.json").read_bytes())
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try:links=[proc/"cwd",proc/"exe",*list((proc/"fd").iterdir())]
        except (PermissionError,FileNotFoundError):continue
        for link in links:
            try:value=os.readlink(link)
            except OSError:continue
            assert not(value==str(STAGE) or value.startswith(str(STAGE)+"/")),proc.name
    allocated=512*sum(p.lstat().st_blocks for p in [STAGE,*STAGE.rglob("*")])
    os.sync()
    before=shutil.disk_usage(STAGE.parent).free
    shutil.rmtree(STAGE)
    os.sync()
    after=shutil.disk_usage(STAGE.parent).free
    assert not STAGE.exists() and sha(STORE/ARCHIVE)==receipt["archive_sha256"]
    save(STORE/"STUDY-CLEANUP.json",dict(status="PASS",publication_commit=commit,removed_root=str(STAGE),
        removed_files_or_file_links=len(items),removed_allocated_bytes=allocated,free_bytes_before=before,free_bytes_after=after,
        measured_free_space_change=after-before,preserved_private_members=len(members),preserved_reference_generations=11,
        reverified_archive_and_quiescent_owner_inventory=True,recovery="STUDY-REFERENCES.json and STUDY-PRIVATE-RETENTION.json"))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("op",choices=["retain","verify","cleanup"])
    ap.add_argument("--commit")
    a=ap.parse_args()
    if a.op=="retain":retain()
    elif a.op=="cleanup":cleanup(a.commit)
    else:verify()
