"""Privately archive the genuine study inputs and scientific outputs; retire only a verified, idle feature stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

STAGE=Path("/tmp/omicsmatic-sccomp-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/sccomp/study-v1"
ARCHIVE="P145-P228-sccomp-study.tar.gz"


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
    sources=json.loads((STAGE/"STUDY-REFERENCES.json").read_bytes())["objects"]
    assert len(sources)==5
    for r in sources:
        assert r["complete_generation_readback"] and sha(STAGE/"refs"/r["file"])==r["sha256"]
    return {STAGE/"refs"/r["file"] for r in sources}


def select():
    refs=check_refs()
    keep=set(STAGE.glob("STUDY-*.json"))|set(STAGE.glob("study_*.py"))
    keep.update((STAGE/"original").glob("*.h5"))
    for name in ["PMC12696504.1.xml","PMC12696504.1.pdf","PMC13553309.1.xml","PMC13553309.1.pdf",
                 "mmc1.pdf","mmc3.xlsx","family.txt","P145-MOESM5-directory.txt","P145-ena-read_run.json","P145-ena-analysis.json","P145-biosample.json"]:
        keep.add(STAGE/"refs"/name)
    keep.update((STAGE/"refs").glob("41588*"))
    keep.update(p for p in (STAGE/"private").glob("*") if p.is_file() and not p.name.endswith("-cells.tsv"))
    # Per-sample cell files are exact concatenation sections of the retained cells.tsv.
    cells=STAGE/"private/cells.tsv"
    recon=hashlib.sha256()
    for i,sample in enumerate(("CTRL1","CTRL2","CTRL3","SMS1","SMS2","SMS3")):
        with (STAGE/"private"/(sample+"-cells.tsv")).open("rb") as f:
            header=f.readline()
            if i==0:recon.update(header)
            for block in iter(lambda:f.read(1<<20),b""):recon.update(block)
    assert recon.hexdigest()==sha(cells)
    keep.update(p for p in (STAGE/"qualified").rglob("*") if p.is_file())
    keep.update(p for p in (STAGE/"private/extra/direct").rglob("*") if p.is_file())
    for name in ["original-fit.log","comparison.log","diagnosed.tsv","diagnose.log","diagnose.R","final-check.log",
                 "packaged/posterior-draws.tsv.gz","packaged/manifest.yaml"]:
        keep.add(STAGE/"private/extra"/name)
    clinical=json.loads((STAGE/"private/matrices.json").read_bytes())
    assert len(clinical)==6 and all(sha(STAGE/"original"/r["source_url"].split("/")[-1])==r["sha256"] for r in clinical.values())
    assert all(p.is_file() and not p.is_symlink() for p in keep)
    assert all(json.loads((STAGE/name).read_bytes())["status"]=="PASS" for name in
               ["STUDY-REFERENCES.json","STUDY-P145.json","STUDY-FIGURE.json","STUDY-PACKAGE.json"])
    return sorted(keep-refs)


def snapshot():
    entries=list(STAGE.rglob("*"))
    for p in entries:
        assert p.lstat().st_uid==os.getuid() and not p.is_mount()
        # A local wheel environment can contain /usr/bin/python links. Remove the link only.
        if p.is_symlink():assert (STAGE/"pdftools") in p.parents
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
    report=dict(status="PASS",private_host_recovery="~/.local/share/omicsmatic/sccomp/study-v1/",
                archive=ARCHIVE,archive_bytes=(STORE/ARCHIVE).stat().st_size,archive_sha256=sha(STORE/ARCHIVE),
                inventory="members.json",inventory_sha256=sha(STORE/"members.json"),member_count=len(members),
                member_bytes=sum(v[0] for v in members.values()),full_member_sha256_readback=True,
                scope="Original human study matrices and source documents, measured study data and private numerical figure/model comparisons. Original deposited matrices remain recoverable in full.",
                restore="On the authorized host compare archive and inventory SHA256, extract the archive under a private working directory, and source qualified/original/original/restore.R to reconstruct the CmdStan fit. The directly fitted test.rds can be restored under the original staging path or its fitted CSV paths remapped.")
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
        measured_free_space_change=after-before,preserved_private_members=len(members),preserved_reference_generations=5,
        reverified_archive_and_quiescent_owner_inventory=True,recovery="STUDY-REFERENCES.json and STUDY-PRIVATE-RETENTION.json"))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("op",choices=["retain","verify","cleanup"])
    ap.add_argument("--commit")
    a=ap.parse_args()
    if a.op=="retain":retain()
    elif a.op=="cleanup":cleanup(a.commit)
    else:verify()
