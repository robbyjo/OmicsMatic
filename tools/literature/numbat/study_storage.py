"""Preserve observation vectors and study originals. Retire only the verified study stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

ROOT = Path("/tmp/omicsmatic-numbat-study-20261208")
DEST = Path.home()/".local/share/omicsmatic/numbat/study-v1"
TAR = "p117-numbat-study.tar.gz"


def streamhash(f):
    h=hashlib.sha256()
    while True:
        block=f.read(2<<20)
        if not block: return h.hexdigest()
        h.update(block)


def sha(path):
    with path.open("rb") as f: return streamhash(f)


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2)+"\n")


def verify():
    inv=json.loads((DEST/"inventory.json").read_bytes())
    with tarfile.open(DEST/TAR, "r|gz") as tar:
        visited=set()
        for item in tar:
            size, digest=inv[item.name]
            assert item.name not in visited and item.isfile() and item.size==size
            assert streamhash(tar.extractfile(item))==digest
            visited.add(item.name)
        assert visited==set(inv)
    return inv


def snapshot():
    files=list(ROOT.rglob("*"))
    assert all(not p.is_symlink() and not p.is_mount() for p in files)
    return {str(p.relative_to(ROOT)):[p.stat().st_size,p.stat().st_mtime_ns] for p in files if p.is_file()}


def retain():
    assert ROOT.resolve()==ROOT
    refs=json.loads((ROOT/"STUDY-REFERENCES.json").read_bytes())
    assert len(refs["objects"])==4
    replace=set()
    for r in refs["objects"]:
        path=ROOT/"refs"/r["restore"][-1]
        assert r["complete_generation_readback"] and sha(path)==r["sha256"]
        replace.add(path)
    for name in ("ATLAS","FIGURE","PACKAGE"):
        assert json.loads((ROOT/("STUDY-"+name+".json")).read_bytes())["status"]=="PASS"
    keep={p for p in (ROOT/"refs").iterdir() if p.is_file() and p not in replace}
    keep.update(p for p in (ROOT/"private").iterdir() if p.is_file())
    keep.update((ROOT/"package").glob("*/composition.tsv"))
    keep.update(ROOT.glob("study_*.py"))
    keep.update(ROOT.glob("study_*.R"))
    keep.update(ROOT.glob("STUDY-*.json"))
    DEST.mkdir(mode=0o700,parents=True,exist_ok=True)
    assert not (DEST/TAR).exists() and not (DEST/"inventory.json").exists()
    inv={}
    with tarfile.open(DEST/TAR,"x:gz",compresslevel=2) as tar:
        for p in sorted(keep):
            assert p.is_file() and not p.is_symlink()
            name=str(p.relative_to(ROOT))
            inv[name]=[p.stat().st_size,sha(p)]
            tar.add(p,arcname=name,recursive=False)
    write(DEST/"inventory.json",inv)
    assert verify()==inv
    report=dict(status="PASS",members=len(inv),uncompressed_bytes=sum(v[0] for v in inv.values()),
                compressed_bytes=(DEST/TAR).stat().st_size,archive_sha256=sha(DEST/TAR),
                inventory_sha256=sha(DEST/"inventory.json"),all_private_members_read_back=True,
                scope="Original public article, supplement and Fig. S31, original institutional atlas category codes/dictionaries, older Zenodo notebook, figure-label and numerical extracts, and all three packaged scientific tables. Text, figure and raw donor metadata remain on the authorized host. Reusable public source manifests and current notebook are generation-pinned in GCS.",
                restore="On the authorized host, ~/.local/share/omicsmatic/numbat/study-v1/p117-numbat-study.tar.gz and inventory.json; run study_storage.py verify.")
    write(ROOT/"STUDY-PRIVATE-RETENTION.json",report)
    shutil.copy2(ROOT/"STUDY-PRIVATE-RETENTION.json",DEST/"STUDY-PRIVATE-RETENTION.json")
    shutil.copy2(ROOT/"study_storage.py",DEST/"study_storage.py")
    write(DEST/"scratch.json",snapshot())


def cleanup(commit):
    assert len(commit)==40 and all(c in "0123456789abcdef" for c in commit)
    assert ROOT.resolve()==ROOT and ROOT.parent==Path("/tmp")
    assert ROOT.stat().st_uid==os.getuid()
    inv=verify()
    report=json.loads((DEST/"STUDY-PRIVATE-RETENTION.json").read_bytes())
    assert sha(DEST/TAR)==report["archive_sha256"] and sha(DEST/"inventory.json")==report["inventory_sha256"]
    refs=json.loads((ROOT/"STUDY-REFERENCES.json").read_bytes())
    for r in refs["objects"]:
        assert r["complete_generation_readback"] and sha(ROOT/"refs"/r["restore"][-1])==r["sha256"]
    files=snapshot()
    assert files==json.loads((DEST/"scratch.json").read_bytes())
    assert all(p.stat().st_uid==os.getuid() for p in ROOT.rglob("*"))
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try: links=[proc/"cwd",proc/"exe",*list((proc/"fd").iterdir())]
        except (FileNotFoundError,PermissionError):continue
        for link in links:
            try: target=os.readlink(link)
            except OSError:continue
            assert not(target==str(ROOT) or target.startswith(str(ROOT)+"/")),proc.name
    allocated=sum(p.stat().st_blocks for p in [ROOT,*ROOT.rglob("*")])*512
    os.sync()
    before=shutil.disk_usage(ROOT.parent).free
    shutil.rmtree(ROOT)
    os.sync()
    after=shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists() and sha(DEST/TAR)==report["archive_sha256"]
    write(DEST/"STUDY-CLEANUP.json",dict(status="PASS",publication_commit=commit,removed_root=str(ROOT),
          removed_files=len(files),removed_allocated_bytes=allocated,free_space_before=before,free_space_after=after,
          measured_free_space_change=after-before,preserved_private_members=len(inv),reference_generations=4,
          process_ownership_and_unchanged_inventory_verified=True,recovery="STUDY-REFERENCES.json and STUDY-PRIVATE-RETENTION.json"))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("verb",choices=["retain","verify","cleanup"])
    p.add_argument("--published-commit")
    a=p.parse_args()
    if a.verb=="retain":retain()
    elif a.verb=="verify":verify()
    else:cleanup(a.published_commit)
