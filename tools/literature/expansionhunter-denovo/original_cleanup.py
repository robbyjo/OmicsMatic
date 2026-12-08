"""Retire only the owned EHdn staging tree after verified publication and release by all users."""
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
from original_setup import EXE,save,sha

def reference_ok(ref):
    key=ref["object"]+"#"+ref["generation"]
    with sp.Popen(["gcloud","storage","cat",key],stdout=sp.PIPE) as proc:
        h=hashlib.sha256();n=0
        for block in iter(lambda:proc.stdout.read(1048576),b""):n+=len(block);h.update(block)
        assert proc.wait()==0 and n==ref["bytes"] and h.hexdigest()==ref["sha256"]
def no_handles(root):
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for fd in [proc/"cwd",*(proc/"fd").iterdir()]:
                target=os.readlink(fd);assert target!=str(root) and not target.startswith(str(root)+"/"),(proc.name,target)
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
def main(publication,execute):
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    r=Path("/tmp/omicsmatic-ehdn-original-20261208")
    assert r.resolve()==r and not r.is_symlink() and r.stat().st_uid==os.getuid()
    evidence={n:json.loads((r/("ORIGINAL-"+n+".json")).read_text()) for n in ["RUNTIME","REFERENCES","COMPARISON","DIAGNOSTICS","COUNTS","RETENTION"]}
    assert all(x["status"]=="PASS" for x in evidence.values())
    assert sha(EXE)==evidence["RUNTIME"]["executable_sha256"] and "ExpansionHunter Denovo v0.9.0" in sp.check_output([EXE,"--version"],text=True,stderr=sp.STDOUT)
    retention=evidence["RETENTION"];archive=Path(os.path.expandvars(retention["private_archive"]));assert sha(archive)==retention["archive_sha256"]
    inventory=archive.with_suffix(".inventory.json");assert sha(inventory)==retention["inventory_sha256"]
    names=json.loads(inventory.read_bytes())
    with tarfile.open(archive) as tf:
        assert len(tf.getnames())==len(names) and set(tf.getnames())==set(names)
        for item in tf:
            assert sha(r/item.name)==names[item.name]
            with tf.extractfile(item) as raw:assert hashlib.file_digest(raw,"sha256").hexdigest()==names[item.name]
    with ThreadPoolExecutor(3) as pool:list(pool.map(reference_ok,evidence["REFERENCES"]["references"]))
    allowed=set("""binary.tgz source.tgz source references human direct packaged diagnostics __pycache__ compare.log counts.log
        diag.log direct.log direct-six.log prefetch.log refs.log retention.log original_compare.py original_diagnostics.py
        original_direct.py original_evidence.py original_references.py original_retain.py original_setup.py original_cleanup.py""".split())
    allowed.update("ORIGINAL-"+n+".json" for n in evidence)
    actual={p.name for p in r.iterdir()};assert actual<=allowed,actual-allowed
    n=logical=links=0
    for p in r.rglob("*"):
        assert p.name!=".git" and not p.is_mount() and p.lstat().st_uid==os.getuid(),p
        if p.is_symlink():
            assert p.parent==r/"packaged/path with spaces" and p.name.endswith(" sample.json"),p
            assert p.resolve()==r/"packaged"/p.name.removesuffix(" sample.json")/"original/sample.str_profile.json",p
            links+=1
        elif p.is_file():n+=1;logical+=p.stat().st_size
    no_handles(r);before=shutil.disk_usage(r).free
    if execute:shutil.rmtree(r)
    after=shutil.disk_usage("/tmp").free
    report=dict(status="PASS" if execute else "PREFLIGHT",publication=publication,retired_root=str(r) if execute else None,
        top_level_inventory=sorted(actual),regular_files=n,logical_bytes=logical,verified_internal_symlinks=links,before_free_bytes=before,
        after_free_bytes=after,measured_free_change_bytes=after-before,archive=retention["private_archive"],archive_sha256=retention["archive_sha256"],
        private_members_reread=len(names),reference_generations_reread=len(evidence["REFERENCES"]["references"]),retained_runtime_sha256=sha(EXE),
        live_handles=0,utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if execute:
        assert not r.exists();save(archive.parent/"ORIGINAL-CLEANUP.json",report)
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--publication",required=True);a.add_argument("--execute",action="store_true")
    opts=a.parse_args();main(opts.publication,opts.execute)
