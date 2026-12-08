"""Privately archive the genuine study inputs and scientific outputs; retire only a verified, idle feature stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

STAGE=Path("/tmp/omicsmatic-lcv-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/lcv/study-v1"
ARCHIVE="P131-LCV-study.tar.gz"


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
    assert len(refs)==9 and all(r["complete_generation_readback"] for r in refs)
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
    assert json.loads((STAGE/"STUDY-PACKAGE.json").read_bytes())["status"]=="PASS"
    assert json.loads((STAGE/"STUDY-INPUTS.json").read_bytes())["status"]=="PASS"
    assert json.loads((STAGE/"STUDY-FINAL-REPLAY.json").read_bytes())["status"]=="PASS"
    for name in ("IBS","GSD"):
        r=json.loads((STAGE/"analysis"/(name+".source.json")).read_bytes())
        plain=STAGE/"refs"/(name+".tsv.transfer-part")
        assert sha(plain)==r["source_sha256"] and sha(STAGE/"refs"/r["local"])==r["local_sha256"]
    keep={f for f in STAGE.rglob("*") if f.is_file() and f not in restored and f.suffix!=".jar"
          and not f.name.endswith(".transfer-part") and f.name not in {"GORD-quoted.tsv.gz","MDD2025-quoted-munged.tsv.gz"} and not (f.parent.name=="quoted-harmonization" and f.name in {"aligned.tsv","decisions.tsv"}) and not (f.name=="aligned.tsv" and f.parent.name.startswith("harmonize-"))
          and (STAGE/"refs/ld") not in f.parents and "__pycache__" not in f.parts and f.stat().st_size>0}
    quoted=json.loads((STAGE/"analysis/final/GORD.json").read_bytes())["quoted_harmonize_byte_identity"]
    assert quoted=={"aligned.tsv":True,"decisions.tsv":True}
    for trait in ("GORD","PUD","IBS","GSD"):
        harmonization=STAGE/"analysis/packaged"/("harmonization-"+trait+".json")
        assert json.loads(harmonization.read_bytes())["all_keys_in_identical_order"]
    assert {STAGE/"study_original.R",STAGE/"study_compare.py",STAGE/"study_storage.py"} <= keep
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
    report=dict(status="PASS",private_host_recovery="~/.local/share/omicsmatic/lcv/study-v1/",
                archive=ARCHIVE,archive_bytes=(STORE/ARCHIVE).stat().st_size,archive_sha256=sha(STORE/ARCHIVE),
                inventory="members.json",inventory_sha256=sha(STORE/"members.json"),member_count=len(members),
                member_bytes=sum(v[0] for v in members.values()),full_member_sha256_readback=True,
                scope="Five complete public clinical GWAS inputs, kept privately under original data terms, study-specific processed data, independently aligned pairs, direct R and packaged comparisons. Restore nine shared public LD and publication metadata references by immutable generation.",
                restore="On the authorized host verify the archive and inventory digests, extract in a private fresh directory and verify all members. Restore the nine immutable reusable study objects in STUDY-REFERENCES.json at their listed relative paths.")
    refs=json.loads((STAGE/"STUDY-REFERENCES.json").read_bytes())["objects"]
    report["public_references"]=[dict(file=v["file"],uri=v["uri"],generation=v["generation"]) for v in refs]
    report["private_study_inputs"]=["PGC 2025 EUR MDD excluding 23andMe (Figshare file 51487019)",
        "Wu 2021 GORD","Wu 2021 PUD","IBS GCST90016564","Gallstones GCST90128518"]
    report["private_scope_reason"]="The five clinical summary GWAS files are study inputs. Retain exact source bytes or lossless copies and all per-SNP derived results on the authorized host; only non-identifying model summaries are published. Full source URLs, bytes and checksums are in STUDY-INPUTS.json. The iPSYCH 2023 file and original first-order GI GWAS were never acquired."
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
        measured_free_space_change=after-before,preserved_private_members=len(members),preserved_reference_generations=9,
        reverified_archive_and_quiescent_owner_inventory=True,recovery="STUDY-REFERENCES.json and STUDY-PRIVATE-RETENTION.json"))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("op",choices=["retain","verify","cleanup"])
    ap.add_argument("--commit")
    a=ap.parse_args()
    if a.op=="retain":retain()
    elif a.op=="cleanup":cleanup(a.commit)
    else:verify()
