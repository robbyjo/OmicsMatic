"""Scope-checked retirement of original staging after published science and explicit release of all consumers."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import tarfile
import time
from original_setup import CALLER, save, sha

def reference_check(ref):
    obj=ref["object"]+"#"+ref["generation"]
    with sp.Popen(["gcloud","storage","cat",obj],stdout=sp.PIPE) as p:
        h=hashlib.sha256();n=0
        for block in iter(lambda:p.stdout.read(1048576),b""):n+=len(block);h.update(block)
        assert p.wait()==0 and n==ref["bytes"] and h.hexdigest()==ref["sha256"]

def main(publication,execute):
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    r=Path("/tmp/omicsmatic-expansionhunter-original-20261208")
    assert r.resolve()==r and r.is_dir() and not r.is_symlink() and r.stat().st_uid==os.getuid()
    records={n:json.loads((r/("ORIGINAL-"+n+".json")).read_text()) for n in ["RUNTIME","REFERENCES","COMPARISON","DIAGNOSTICS","NATIVE-SMALL","RETENTION"]}
    assert all(x["status"]=="PASS" for x in records.values())
    assert sha(CALLER)==records["RUNTIME"]["executable_sha256"] and "ExpansionHunter v5.0.0" in sp.check_output([CALLER,"--version"],text=True)
    rr=records["RETENTION"];archive=Path(os.path.expandvars(rr["archive"]));assert sha(archive)==rr["sha256"]
    inv=json.loads(Path(str(archive)+".members.json").read_text())
    with tarfile.open(archive) as tf:
        assert set(tf.getnames())==set(inv)
        for m in tf:
            with tf.extractfile(m) as src:assert hashlib.file_digest(src,"sha256").hexdigest()==inv[m.name]["sha256"]
            assert sha(r/m.name)==inv[m.name]["sha256"]
    with concurrent.futures.ThreadPoolExecutor(3) as workers:
        list(workers.map(reference_check,records["REFERENCES"]["references"]))
    allowed=set("""__pycache__ analysis-set.fna.gz binary.tgz source.tgz diagnostics direct example human native-small packaged references
      pilot-97434d57 pilot-8c25c966 index-source-probe diagnostics.log direct.log native-small.log packaged.log refs.log setup.log setup2.log retention.log
      original_cleanup.py original_compare.py original_diagnostics.py original_references.py original_retain.py original_setup.py original_small.py
      HG002.GRCh38.2x250.bam.bai HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz.tbi HG002_GRCh38_TandemRepeats_v1.0.1_Tier1.bed.gz.tbi""".split())
    allowed.update("ORIGINAL-"+n+".json" for n in records)
    actual={p.name for p in r.iterdir()};assert actual<=allowed,actual-allowed
    symlinks={
        "diagnostics/variants.bam":"example/input/variants.bam","diagnostics/reference.fa":"example/input/reference.fa",
        "diagnostics/short/variants.bam":"example/input/variants.bam","diagnostics/short/variants.bai":"example/input/variants.bam.bai",
        "diagnostics/csi/variants.bam":"example/input/variants.bam","index-source-probe/short/variants.bam":"example/input/variants.bam",
        "index-source-probe/short/variants.bai":"example/input/variants.bam.bai","index-source-probe/csi/variants.bam":"example/input/variants.bam",
        "pilot-97434d57/diagnostics/variants.bam":"example/input/variants.bam","pilot-97434d57/diagnostics/reference.fa":"example/input/reference.fa"}
    symlinks.update({"pilot-8c25c966/"+n:p for n,p in list(symlinks.items()) if n.startswith("diagnostics/")})
    n=0;logical=0
    for p in r.rglob("*"):
        assert p.name!=".git" and not p.is_mount() and p.lstat().st_uid==os.getuid(),p
        if p.is_symlink():assert p.resolve()==r/symlinks[p.relative_to(r).as_posix()]
        elif p.is_file():n+=1;logical+=p.stat().st_size
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for f in [proc/"cwd",*(proc/"fd").iterdir()]:
                t=os.readlink(f);assert t!=str(r) and not t.startswith(str(r)+"/"),(proc.name,t)
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
    before=shutil.disk_usage(r).free
    if execute:shutil.rmtree(r)
    after=shutil.disk_usage("/tmp").free
    report=dict(status="PASS" if execute else "PREFLIGHT",publication=publication,retired_root=str(r) if execute else None,
        top_level_inventory=sorted(actual),regular_files=n,logical_bytes=logical,before_free_bytes=before,after_free_bytes=after,
        measured_free_change_bytes=after-before,archive=rr["archive"],archive_sha256=rr["sha256"],private_members_reread=len(inv),
        reference_generations_reread=len(records["REFERENCES"]["references"]),retained_runtime_sha256=sha(CALLER),live_handles=0,
        utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if execute:
        assert not r.exists();save(archive.parent/"ORIGINAL-CLEANUP.json",report)
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--publication",required=True);ap.add_argument("--execute",action="store_true");a=ap.parse_args();main(a.publication,a.execute)
