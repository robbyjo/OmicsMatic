"""Retire this exact original-run scratch only after scientific publication and consumer release."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile

ROOT=Path("/tmp/omicsmatic-metilene-original-20261208")
ALLOWED=set("""A.bed B.bed C.bed D.bed MetileneOriginal.java __pycache__ bioconda both.bed bsseq-commit.json bsseq-tree.json cell-check.tsv class-preflight conda.json direct direct-run.log downloads empty-check.bed galaxy help.txt human input-guard-checks invalid-coordinate-control minimal-0.tsv minimal-2.tsv minimal-4.tsv mixed-check.bed nested.bed official-help.txt one.bed original_cleanup.py original_compare.py original_count_matrix.R original_direct.py original_galaxy.py original_parser.py original_references.py original_retain.py original_setup.py package packaged-final packaged-release references repeated.bed samediff.bed source source-url.txt study-env.yml""".split())
RECEIPTS=("COMPARISON","DIRECT","GALAXY","INPUT-CONTROLS","PARSER","REFERENCES","RETENTION","RUNTIME")
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def snapshot():
    rows=[]
    for p in ROOT.rglob("*"):
        s=p.lstat()
        assert s.st_dev==ROOT.stat().st_dev and s.st_uid==os.getuid(),p
        rows.append((p.relative_to(ROOT).as_posix(),s.st_size,s.st_mtime_ns,s.st_blocks*512,p.is_file() and not p.is_symlink()))
    return sorted(rows)
def no_consumer():
    proc=Path("/proc");mine=set()
    node=os.getpid()
    while node>0 and node not in mine:
        mine.add(node)
        try:node=int((proc/str(node)/"stat").read_text().rsplit(")",1)[1].split()[1])
        except (FileNotFoundError,PermissionError):break
    for process in proc.iterdir():
        if not process.name.isdecimal() or int(process.name) in mine:continue
        try:
            if process.stat().st_uid!=os.getuid():continue
            values=[os.readlink(process/"cwd")]
            values.extend(os.readlink(fd) for fd in (process/"fd").iterdir() if fd.is_symlink())
            if any(v==str(ROOT) or v.startswith(str(ROOT)+"/") for v in values):
                raise RuntimeError("Active feature consumer PID "+process.name)
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
def main():
    p=argparse.ArgumentParser();p.add_argument("publication");p.add_argument("jar_sha256");p.add_argument("receipt",type=Path)
    p.add_argument("--remove",action="store_true");o=p.parse_args()
    assert re.fullmatch(r"[0-9a-f]{40}",o.publication) and re.fullmatch(r"[0-9a-f]{64}",o.jar_sha256)
    assert ROOT.resolve()==ROOT and not ROOT.is_symlink() and ROOT.parent==Path("/tmp")
    assert not (ROOT/".git").exists() and ROOT not in o.receipt.resolve().parents
    names={p.name for p in ROOT.iterdir()};ok=ALLOWED|{"ORIGINAL-"+n+".json" for n in RECEIPTS}|{"input-guard-checks-"+o.jar_sha256[:12]}
    assert not names-ok,"Unexpected top-level item: "+str(names-ok)
    metadata={n:json.loads((ROOT/("ORIGINAL-"+n+".json")).read_text()) for n in RECEIPTS}
    for n in ("COMPARISON","GALAXY","PARSER"):assert metadata[n]["jar_sha256"]==o.jar_sha256
    retain=metadata["RETENTION"];assert retain["release_jar_sha256"]==o.jar_sha256
    archive=Path(retain["private_path"].replace("$HOME",str(Path.home()),1))
    assert ROOT not in archive.resolve().parents and sha(archive)==retain["sha256"]
    hashes=json.loads((archive.parent/(archive.name+".members.json")).read_text())
    with tarfile.open(archive) as t:
        assert sorted(t.getnames())==sorted(hashes)
        for item in t:
            with t.extractfile(item) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==hashes[item.name]
    for item in metadata["REFERENCES"]["open_source_references"]:
        obj=item["object"]+"#"+item["generation"]
        raw=subprocess.check_output(["gcloud","storage","cat",obj])
        assert len(raw)==item["bytes"] and hashlib.sha256(raw).hexdigest()==item["sha256"]
    runtime=Path.home()/".local/opt/omicsmatic/metilene/0.2-8/bin/metilene"
    assert sha(runtime)==metadata["RUNTIME"]["original_linux64_sha256"]
    initial=snapshot();no_consumer()
    disk=shutil.disk_usage(ROOT.parent).free
    assert initial==snapshot()
    if not o.remove:
        print("Preflight passed:",len(initial),"entries");return
    shutil.rmtree(ROOT)
    after=shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists() and archive.is_file() and runtime.is_file()
    result={"status":"PASS","published_main_commit":o.publication,"release_jar_sha256":o.jar_sha256,
        "removed_root":str(ROOT),"removed_top_level":sorted(names),"entries":len(initial),
        "logical_file_bytes":sum(r[1] for r in initial if r[4]),"filesystem_allocated_bytes":sum(r[3] for r in initial),
        "free_bytes_before":disk,"free_bytes_after":after,"measured_free_bytes_change":after-disk,
        "preserved_private_science":retain["private_path"],"private_members_fully_reread":len(hashes),
        "verified_versioned_gcs_objects":len(metadata["REFERENCES"]["open_source_references"]),
        "preserved_runtime":"$HOME/.local/opt/omicsmatic/metilene/0.2-8","local_feature_build_caches_created":False}
    o.receipt.write_text(json.dumps(result,indent=2)+"\n")
    print(result["logical_file_bytes"],after-disk)
if __name__=="__main__":main()
