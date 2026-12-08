"""Verify scientific custody and original Git/source reachability before retiring this one completed stage."""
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
from original_inputs import PIN,SOURCE,save,sha

def reference_ok(ref):
    with sp.Popen(["gcloud","storage","cat",ref["object"]+"#"+ref["generation"]],stdout=sp.PIPE) as p:
        h=hashlib.sha256();n=0
        for b in iter(lambda:p.stdout.read(1048576),b""):h.update(b);n+=len(b)
        assert p.wait()==0 and n==ref["bytes"] and h.hexdigest()==ref["sha256"]
def main(publication,execute):
    r=Path("/tmp/omicsmatic-re2c-original-20261208")
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    assert r.resolve()==r and not r.is_symlink() and r.stat().st_uid==os.getuid()
    evidence={n:json.loads((r/f"ORIGINAL-{n}.json").read_text()) for n in ["INPUTS","RUNTIME","REFERENCES","COMPARISON","DIAGNOSTICS","RETENTION"]}
    assert all(x["status"]=="PASS" for x in evidence.values())
    src=r/"source"
    def git(*args):return sp.check_output(["git",*args],cwd=src,text=True).strip()
    assert git("rev-parse","HEAD")==git("rev-parse","refs/remotes/origin/main")==PIN and not git("status","--porcelain","--ignored")
    assert git("worktree","list","--porcelain").count("worktree ")==1 and not (src/".git/MERGE_HEAD").exists()
    assert git("remote","get-url","origin")=="https://github.com/cuelee/RE2C.git"
    refs=evidence["REFERENCES"]["references"]
    with ThreadPoolExecutor(2) as pool:list(pool.map(reference_ok,refs))
    for n,h in evidence["RUNTIME"]["source_sha256"].items():assert sha(SOURCE/n)==sha(src/n)==h
    rr=evidence["RETENTION"];archive=Path(os.path.expandvars(rr["archive"]));assert sha(archive)==rr["archive_sha256"]
    inventory=archive.with_suffix(".inventory.json");assert sha(inventory)==rr["inventory_sha256"]
    files=json.loads(inventory.read_bytes())
    with tarfile.open(archive) as tf:
        assert len(tf.getnames())==len(files) and set(tf.getnames())==set(files)
        for m in tf:
            assert sha(r/m.name)==files[m.name]
            with tf.extractfile(m) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==files[m.name]
    allowed=set("""source direct-profile giant cases direct pilot diagnostics packaged __pycache__ refs original_cleanup.py
        original_inputs.py original_compare.py original_diagnostics.py original_references.py original_retain.py
        inputs.log compare.log diagnostics.log refs.log retain.log""".split())
    allowed.update("ORIGINAL-"+n+".json" for n in evidence)
    actual={p.name for p in r.iterdir()};assert actual<=allowed,actual-allowed
    n=logical=0
    for f in r.rglob("*"):
        assert (f.name!=".git" or f==src/".git") and not f.is_mount() and not f.is_symlink() and f.stat().st_uid==os.getuid(),f
        if f.is_file():n+=1;logical+=f.stat().st_size
    for p in Path("/proc").glob("[0-9]*"):
        try:
            if p.stat().st_uid!=os.getuid() or p.name==str(os.getpid()):continue
            for fd in [p/"cwd",*(p/"fd").iterdir()]:
                v=os.readlink(fd);assert v!=str(r) and not v.startswith(str(r)+"/"),(p.name,v)
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue
    before=shutil.disk_usage(r).free
    if execute:shutil.rmtree(r)
    after=shutil.disk_usage("/tmp").free
    out=dict(status="PASS" if execute else "PREFLIGHT",publication=publication,retired_root=str(r) if execute else None,
        regular_files=n,logical_bytes=logical,before_free_bytes=before,after_free_bytes=after,measured_free_change_bytes=after-before,
        original_source_commit=PIN,verified_clean_standalone_upstream_clone=True,installed_runtime_files_checked=len(evidence["RUNTIME"]["source_sha256"]),
        archive=rr["archive"],archive_sha256=rr["archive_sha256"],private_members_reread=len(files),reference_generations_reread=len(refs),
        live_handles=0,top_level_inventory=sorted(actual),utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if execute:assert not r.exists();save(archive.parent/"ORIGINAL-CLEANUP.json",out)
    print(json.dumps(out,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--publication",required=True);p.add_argument("--execute",action="store_true");v=p.parse_args();main(v.publication,v.execute)
