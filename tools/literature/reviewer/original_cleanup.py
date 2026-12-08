"""Verify scientific restoration, task ownership and live readers before retiring the published stage."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import tarfile
import time
from original_inputs import EXE,HG,PIN,save,sha
from original_retain import verify_archive

def reference_ok(ref):
    with sp.Popen(["gcloud","storage","cat",ref["object"]+"#"+ref["generation"]],stdout=sp.PIPE) as p:
        digest=hashlib.sha256();size=0
        for block in iter(lambda:p.stdout.read(1048576),b""):
            digest.update(block);size+=len(block)
        assert p.wait()==0 and digest.hexdigest()==ref["sha256"] and size==ref["bytes"]

def main(publication,execute):
    r=Path("/tmp/omicsmatic-reviewer-original-20261208")
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    assert r.resolve()==r and not r.is_symlink() and r.stat().st_uid==os.getuid()
    e={n:json.loads((r/("ORIGINAL-"+n+".json")).read_text()) for n in ["COMPARISON","DIAGNOSTICS","RUNTIME","REFERENCES","RETENTION"]}
    assert all(v["status"]=="PASS" for v in e.values())
    env=e["RUNTIME"];ret=e["RETENTION"];assert env["commit"]==PIN
    assert sha(EXE)==env["executable_sha256"] and sp.check_output([EXE,"--version"],stderr=sp.STDOUT,text=True).strip()==env["version_banner"]
    assert sha(HG)==env["previous_HG002_archive_sha256"]==ret["earlier_expansionhunter_inputs_archive_sha256"]
    archive=Path(os.path.expandvars(ret["archive"]));inventory=archive.with_suffix(".inventory.json")
    assert sha(archive)==ret["archive_sha256"] and sha(inventory)==ret["inventory_sha256"]
    files=json.loads(inventory.read_text());assert len(files)==ret["fully_reread_members"]
    verify_archive(archive,files)
    for k,v in files.items():assert sha(r/k)==v
    refs=e["REFERENCES"]["references"]+e["REFERENCES"]["existing_chromosome_generations"]
    with ThreadPoolExecutor(3) as pool:list(pool.map(reference_ok,refs))
    expected_source=set()
    with tarfile.open(r/"release/source.tgz") as src:
        for m in src:
            if not m.isfile():continue
            parts=Path(m.name).parts
            assert parts[0]=="REViewer-"+PIN and ".." not in parts
            relative=Path(*parts[1:]);expected_source.add(relative)
            with src.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==sha(r/"source"/relative)
    assert expected_source=={p.relative_to(r/"source") for p in (r/"source").rglob("*") if p.is_file()}
    links={"diagnostics/unindexed.bam":"inputs/direct/HG002-seeking/sorted.bam","diagnostics/unindexed.fa":"references/genome.fa","indices/short-bai/graph.bai":"inputs/direct/HG002-seeking/sorted.bam.bai"}
    for k in ["long-csi","short-bai","short-csi"]:links["indices/"+k+"/graph.bam"]="inputs/direct/HG002-seeking/sorted.bam"
    names=set("""direct source references inputs.log refs.log tagged-oracles release inputs indices EH5-references.json
        __pycache__ packaged diagnostics compare.log diagnostics.log retain.log original_cleanup.py original_inputs.py
        original_compare.py original_diagnostics.py original_references.py original_retain.py""".split())
    names.update("ORIGINAL-"+n+".json" for n in e)
    actual={p.name for p in r.iterdir()};assert actual<=names,actual-names
    n=logical=0;actual_links=set()
    for p in r.rglob("*"):
        assert p.name!=".git" and not p.is_mount() and p.lstat().st_uid==os.getuid()
        if p.is_symlink():
            k=str(p.relative_to(r));assert k in links and p.resolve()==r/links[k];actual_links.add(k)
        elif p.is_file():
            n+=1;logical+=p.stat().st_size
    assert actual_links==set(links)
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for fd in [proc/"cwd",*(proc/"fd").iterdir()]:
                loc=os.readlink(fd);assert loc!=str(r) and not loc.startswith(str(r)+"/"),proc.name
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue
    before=shutil.disk_usage(r).free
    if execute:
        preflight=archive.parent/"preflight.json"
        if preflight.exists():
            checked=json.loads(preflight.read_text())
            assert not preflight.is_symlink() and preflight.stat().st_uid==os.getuid()
            assert checked["status"]=="PREFLIGHT" and checked["archive_sha256"]==ret["archive_sha256"]
            preflight.unlink()
        shutil.rmtree(r)
    after=shutil.disk_usage("/tmp").free
    result=dict(status="PASS" if execute else "PREFLIGHT",publication=publication,retired_root=str(r) if execute else None,
        regular_files=n,logical_bytes=logical,task_owned_symlinks=len(links),before_free_bytes=before,after_free_bytes=after,
        measured_free_change_bytes=after-before,archive=ret["archive"],archive_sha256=ret["archive_sha256"],private_members_reread=len(files),
        previous_input_archive_sha256=env["previous_HG002_archive_sha256"],source_archive_commit=PIN,tagged_source_files_rechecked=len(expected_source),
        original_executable_sha256=env["executable_sha256"],reference_generations_reread=len(refs),top_level_inventory=sorted(actual),
        mounted_subtrees=0,nested_git_worktrees=0,live_handles=0,utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if execute:
        assert not r.exists()
        save(archive.parent/"ORIGINAL-CLEANUP.json",result)
    print(json.dumps(result,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--publication",required=True);p.add_argument("--execute",action="store_true")
    a=p.parse_args();main(a.publication,a.execute)
