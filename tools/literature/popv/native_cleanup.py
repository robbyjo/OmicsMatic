"""Retire the verified popV native benchmark staging area after publication."""
import argparse
import base64
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tarfile

ROOT=Path("/tmp/omicsmatic-popv-native-20261208")
BASE=Path.home()/".local/share/omicsmatic/popv"
EXPECTED=set("NATIVE-REFERENCES.json evidence evidence-retention.json fold-retention.json export_ancestor_order.py export_classifier.py native_compare.py native_fit.py native_fold_retain.py native_notebook.py native_pipeline_reference.py native_reduced_folds.py native_references.py native_retain.py native_votes.py obonet100 packages omicsmatic-corrected.jar omicsmatic-final.jar omicsmatic-pilot.jar references.log setup.log source wheels native_cleanup.py".split())
JARS={"omicsmatic-corrected.jar":"157e28c055e892e5ab7f36dde1820e55f802fe7094a1a575e17d99656ec6fccc",
      "omicsmatic-final.jar":"975bf8f16d9d3e15b2c2128385627f4493aeb65a94903a861d2cd982b8d2ec78",
      "omicsmatic-pilot.jar":"427fa310be2265b3ab0cecf799292e6d7a73e64a5e0bcc4bbe3b301969dffbef"}


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def archive_members(receipt,location):
    b=(ROOT/receipt).read_bytes();r=json.loads(b)
    arc=Path(r["private_archive"]);idx=Path(r["private_member_index"])
    assert arc.resolve()==arc and idx.resolve()==idx and arc.parent==idx.parent==BASE/location
    assert arc.with_name("retention.json").read_bytes()==b and sha(arc)==r["archive_sha256"] and sha(idx)==r["index_sha256"]
    members=json.loads(idx.read_bytes());actual={}
    with tarfile.open(arc,"r|gz") as tar:
        for item in tar:
            assert item.isfile() and item.name not in actual
            with tar.extractfile(item) as f:actual[item.name]={"bytes":item.size,"sha256":hashlib.file_digest(f,"sha256").hexdigest()}
    assert actual==members and len(actual)==r["member_count"]
    return members,dict(archive=str(arc),sha256=r["archive_sha256"],index=str(idx),index_sha256=r["index_sha256"],members=len(actual))


def package_files(base):
    actual={p for p in base.rglob("*") if p.is_file()};known=set()
    for rec in base.glob("*.dist-info/RECORD"):
        with rec.open() as f:
            for name,h,_ in csv.reader(f):
                parts=list(Path(name).parts)
                while parts and parts[0]=="..":parts.pop(0)
                file=base.joinpath(*parts)
                assert file in actual and file.resolve().is_relative_to(base),file
                if h:assert h=="sha256="+base64.urlsafe_b64encode(bytes.fromhex(sha(file))).decode().rstrip("="),file
                else:assert file==rec,file
                known.add(file)
    assert actual==known,actual-known
    return len(known)


def no_readers():
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.name==str(os.getpid()) or proc.stat().st_uid!=os.getuid():continue
            targets=[(proc/"cmdline").read_bytes().decode(errors="replace")]
            for entry in [proc/"cwd",*(proc/"fd").iterdir()]:
                try:targets.append(os.readlink(entry))
                except OSError:pass
            assert not any(str(ROOT) in s for s in targets),proc
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue
def main(commit,script_sha,execute):
    assert len(commit)==40 and all(c in "0123456789abcdef" for c in commit)
    assert ROOT.resolve()==ROOT and ROOT.stat().st_uid==os.getuid() and not ROOT.is_mount() and shutil.rmtree.avoids_symlink_attacks
    assert {p.name for p in ROOT.iterdir()}==EXPECTED and not list(ROOT.rglob(".git"))
    assert sha(ROOT/"native_cleanup.py")==script_sha
    for name,h in JARS.items():assert sha(ROOT/name)==h
    first,a=archive_members("evidence-retention.json","native-v1")
    second,b=archive_members("fold-retention.json","native-folds-v1")
    current={**first,**second}
    for name,rec in current.items():
        p=ROOT/name
        assert p.resolve().is_relative_to(ROOT) and p.stat().st_size==rec["bytes"] and sha(p)==rec["sha256"]
    assert all(str(p.relative_to(ROOT)) in current for name in ["evidence","source"] for p in (ROOT/name).rglob("*") if p.is_file())
    software=json.loads((ROOT/"NATIVE-REFERENCES.json").read_bytes())["software"]
    assert len(software)==7 and {v["filename"] for v in software}=={p.name for p in (ROOT/"wheels").iterdir()}
    for v in software:
        assert sha(ROOT/"wheels"/v["filename"])==v["sha256"]
        if v["used"]:assert v["full_readback"] and v["generation"] and v["crc32c"]
    installed=sum(package_files(ROOT/name) for name in ("obonet100","packages"))
    files=logical=allocated=0
    for p in ROOT.rglob("*"):
        st=p.lstat()
        assert st.st_uid==os.getuid() and st.st_dev==ROOT.stat().st_dev and p.resolve().is_relative_to(ROOT)
        assert stat.S_ISDIR(st.st_mode) or stat.S_ISREG(st.st_mode)
        allocated+=st.st_blocks*512
        if p.is_file():files+=1;logical+=st.st_size
    no_readers()
    before=shutil.disk_usage(ROOT).free
    if execute:shutil.rmtree(ROOT)
    after=shutil.disk_usage(ROOT.parent).free
    result=dict(status="PASS" if execute else "PREFLIGHT",utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                publication=commit,removed_root=str(ROOT),top_level=sorted(EXPECTED),regular_files=files,logical_bytes=logical,
                allocated_bytes_including_hard_links=allocated,active_consumers=0,installed_files_checked=installed,
                archive_storage=[a,b],verified_reference_generations=6,free_before=before,free_after=after,free_change=after-before,
                recovery="Restore the original archive and overlay the fold-class supplement using their indexes. The GCS dependency generations are in NATIVE-REFERENCES.json.")
    if execute:
        assert not ROOT.exists()
        with (BASE/"native-folds-v1/cleanup.json").open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    print(result["status"],result["installed_files_checked"],after-before)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--publication",required=True)
    p.add_argument("--script-sha",required=True);p.add_argument("--execute",action="store_true")
    a=p.parse_args();main(a.publication,a.script_sha,a.execute)
