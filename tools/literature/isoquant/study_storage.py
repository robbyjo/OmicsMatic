"""Privately archive the genuine study inputs and scientific outputs; retire only a verified, idle feature stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

STAGE=Path("/tmp/omicsmatic-isoquant-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/isoquant/study-v1"
ARCHIVE="P027-IsoQuant-external-host-study.tar.gz"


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
    assert len(refs)==12 and all(r["complete_generation_readback"] for r in refs)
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
    refs=json.loads((STAGE/"STUDY-REFERENCES.json").read_bytes())["objects"]
    restored={STAGE/r["local"] for r in refs}
    assert not (STAGE/"STUDY-PRIVATE-RETENTION.json").exists()
    assert json.loads((STAGE/"STUDY-PACKAGE.json").read_bytes())["status"]=="PASS_EXTERNAL_HOST_CONTROL"
    assert json.loads((STAGE/"STUDY-FRACTIONAL.json").read_bytes())["status"]=="PASS_EXTERNAL_HOST_CONTROL"
    assert json.loads((STAGE/"STUDY-PUBLICATION.json").read_bytes())["geo"]["GSE288884"]["explicitly_amplicon"]==30
    assert restored==set((STAGE/"refs").iterdir())
    analysis=STAGE/"analysis"
    keep=set(STAGE.glob("study_*"))|set(STAGE.glob("STUDY-*.json"))
    keep.update(p for p in analysis.iterdir() if p.is_file() and (p.suffix in {".bam",".bai",".gtf",".bed",".tsv",".json"} or
                p.name.endswith((".mapping.log",".host-run.log")) or p.name in {"host.log","initial-missing-symbols.log"}))
    keep.update((analysis/"metadata").glob("*.soft"))
    for folder in analysis.iterdir():
        if folder.is_dir() and folder.name.startswith(("direct-","package-","modelcounts-","tpm-","fractional-")):
            # Preserve scientific output and diagnostics; versioned input and reusable indices are independently restorable.
            keep.update(p for p in folder.rglob("*") if p.is_file() and "aux" not in p.parts and p.suffix not in {".db",".lock",".pkl"})
    assert {STAGE/"study_package.py",STAGE/"study_storage.py",analysis/"ERR3245472.bam",analysis/"ERR3245473.bam"}<=keep
    assert all(x.is_file() and not x.is_symlink() for x in keep)
    return sorted(keep)


def snapshot():
    entries=list(STAGE.rglob("*"))
    for p in entries:
        assert p.lstat().st_uid==os.getuid() and not p.is_mount()
        assert not p.is_symlink()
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
    retained=select()
    with tarfile.open(STORE/ARCHIVE,"x:gz",compresslevel=1) as t:
        for p in retained:
            key=str(p.relative_to(STAGE))
            members[key]=[p.stat().st_size,sha(p)]
            t.add(p,arcname=key,recursive=False)
    save(STORE/"members.json",members)
    assert verify()==members
    report=dict(status="PASS",private_host_recovery="~/.local/share/omicsmatic/isoquant/study-v1/",
                archive=ARCHIVE,archive_bytes=(STORE/ARCHIVE).stat().st_size,archive_sha256=sha(STORE/ARCHIVE),
                inventory="members.json",inventory_sha256=sha(STORE/"members.json"),member_count=len(members),
                member_bytes=sum(v[0] for v in members.values()),full_member_sha256_readback=True,
                scope="External young-adult worm direct-RNA alignments in predeclared host genes, sample and gene tables, four independent original fits, packaged original results, native counts/TPMs and scientific validations. Reusable public reference sources restore from exact GCS generations.",
                restore="On the authorized host check the archive and inventory digests, unpack in a fresh directory, then verify each recorded member SHA256. Retrieve the 12 original study references by their exact STUDY-REFERENCES.json generations.")
    refs=json.loads((STAGE/"STUDY-REFERENCES.json").read_bytes())["objects"]
    report["public_references"]=[dict(file=v["file"],uri=v["uri"],generation=v["generation"]) for v in refs]
    save(STORE/"STUDY-PRIVATE-RETENTION.json",report)
    shutil.copy2(STORE/"STUDY-PRIVATE-RETENTION.json",STAGE/"STUDY-PRIVATE-RETENTION.json")
    shutil.copy2(STAGE/"study_storage.py",STORE/"study_storage.py")
    save(STORE/"snapshot.json",snapshot())


def publish_metadata():
    """Retain the revised public source metadata alongside the immutable first scientific archive."""
    old=json.loads((STORE/"snapshot.json").read_bytes())
    now=snapshot()
    changed={name for name in set(old)|set(now) if old.get(name)!=now.get(name)}
    expected={"study_storage.py","study_paper.py","study_inputs.py","study_references.py",
              "STUDY-PUBLICATION.json","STUDY-REFERENCES.json"}
    assert changed==expected,changed
    members=verify()
    assert all(name in members for name in expected)
    out=STORE/"publication-metadata.tar.gz"
    assert not out.exists()
    with tarfile.open(out,"x:gz") as archive:
        for name in sorted(expected):
            archive.add(STAGE/name,arcname=name,recursive=False)
    latest={name:sha(STAGE/name) for name in sorted(expected)}
    with tarfile.open(out,"r:gz") as archive:
        assert {m.name:hash_stream(archive.extractfile(m)) for m in archive}==latest
    check_refs()
    receipt=json.loads((STORE/"STUDY-PRIVATE-RETENTION.json").read_bytes())
    receipt["publication_metadata"]=dict(archive=out.name,archive_bytes=out.stat().st_size,archive_sha256=sha(out),
          member_count=len(latest),member_sha256=latest,all_members_read_back=True,
          restore="After restoring the original scientific archive, overlay these six later source-metadata and verifier files. The scientific tables are identical.")
    save(STORE/"STUDY-PRIVATE-RETENTION.json",receipt)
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
    if "publication_metadata" in receipt:
        latest=receipt["publication_metadata"]
        extra=STORE/latest["archive"]
        assert sha(extra)==latest["archive_sha256"]
        with tarfile.open(extra,"r:gz") as af:
            assert {m.name:hash_stream(af.extractfile(m)) for m in af}==latest["member_sha256"]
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
        measured_free_space_change=after-before,preserved_private_members=len(members),preserved_reference_generations=12,
        reverified_archive_and_quiescent_owner_inventory=True,recovery="STUDY-REFERENCES.json and STUDY-PRIVATE-RETENTION.json"))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("op",choices=["retain","verify","cleanup","publish-metadata"])
    ap.add_argument("--commit")
    a=ap.parse_args()
    if a.op=="retain":retain()
    elif a.op=="cleanup":cleanup(a.commit)
    elif a.op=="publish-metadata":publish_metadata()
    else:verify()
