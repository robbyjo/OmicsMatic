"""Retire only released task-owned staging after publication and exact restore verification."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time
from original_references import save,sha
from original_retain import verify

ROOT=Path("/tmp/omicsmatic-popv-original-20261208")
PREFIX=Path.home()/".local/opt/omicsmatic/popv/0.2.2"
HOLD=Path.home()/".local/share/omicsmatic/popv/mouse-annotation"

def check_reference(ref):
    key=ref["object"]+"#"+ref["generation"]
    with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as proc:
        digest=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        assert proc.wait()==0 and digest==ref["sha256"]

def check_consumers(root,cache):
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()) or proc.stat().st_uid!=os.getuid():continue
        for ptr in [proc/"cwd",proc/"exe",*list((proc/"fd").glob("*"))]:
            try:dest=os.readlink(ptr)
            except OSError:continue
            assert not (dest==str(root) or dest.startswith(str(root)+"/") or dest in cache), (proc.name,dest)

def main(commit,execute):
    assert len(commit)==40 and all(c in "0123456789abcdef" for c in commit)
    assert ROOT.resolve()==ROOT and ROOT.stat().st_uid==os.getuid() and ROOT.parent==Path("/tmp")
    records={name:json.loads((ROOT/f"ORIGINAL-{name}.json").read_text()) for name in ("RUNTIME","REFERENCES","RETENTION")}
    assert all(x["status"]=="PASS" for x in records.values())
    assert json.loads((ROOT/"ORIGINAL-RESTORE.json").read_text())["status"]=="PASS"
    pub=json.loads((ROOT/"ORIGINAL-PUBLICATION.json").read_text())
    assert pub["status"]=="PASS" and pub["all_compared_to_direct_upstream"]
    release=HOLD/("release-"+pub["jar_sha256"][:16])
    assert sha(release/"ORIGINAL-PUBLICATION.json")==sha(ROOT/"ORIGINAL-PUBLICATION.json")
    assert sha(release/"ORIGINAL-DIAGNOSTICS.json")==sha(ROOT/"corrected-diagnostics/ORIGINAL-DIAGNOSTICS.json")
    r=records["RETENTION"];arc=Path(os.path.expandvars(r["private_archive"]));idx=arc.with_name(arc.name+".inventory.json")
    assert arc.parent==HOLD and sha(arc)==r["sha256"] and sha(idx)==r["inventory_sha256"]
    inventory=json.loads(idx.read_text());verify(arc,inventory)
    assert all(sha(ROOT/k)==v for k,v in inventory.items())
    refs=records["REFERENCES"]["references"]
    with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(check_reference,refs))
    rt=records["RUNTIME"]
    assert sha(ROOT/"original_requirements.txt")==rt["lock_sha256"]
    library=PREFIX/"lib/python3.9/site-packages/popv"
    assert all(sha(library/k)==profile["installed_pypi"] for k,profile in rt["modules"].items())
    assert all(sha(PREFIX/"ontology"/ref["object"].split("/")[-1])==ref["sha256"] for ref in refs if "/cl." in ref["object"])
    restored=subprocess.check_output([PREFIX/"bin/python","-m","pip","freeze","--all"])
    assert hashlib.sha256(restored).hexdigest()==rt["lock_sha256"]
    # The stopped initial CellTypist pilot listed every downloaded optional model in its log.
    # Ensure every removable external file is unchanged, belongs to this user and was named there.
    pilot=(ROOT/"neural/log").read_text()
    cache=Path.home()/".celltypist/data/models";old=json.loads((ROOT/"pilot-global-cache-inventory.json").read_text())
    external=[]
    for name,facts in old.items():
        path=cache/name
        assert name in pilot and path.parent==cache and path.resolve()==path and path.stat().st_uid==os.getuid()
        assert sha(path)==facts["sha256"] and path.stat().st_mtime_ns==facts["mtime_ns"]
        external.append(path)
    check_consumers(ROOT,{str(p) for p in external})
    top=sorted(p.name for p in ROOT.iterdir())
    allow={"GSE60361_C1-3005-Expression.txt.gz","GSE60361_series_matrix.txt.gz","coldata.rds","cells.tsv",
      "mouse-query.h5ad","mouse-reference.h5ad","mouse-query-truth.tsv","original_requirements.txt","source-profiles.json",
      "pilot-global-cache-inventory.json","popv-0.2.2","popv-0.2.2.tar.gz","popv-0.2.2-py3-none-any.whl","reproducibility.yml",
      "pip-cache","__pycache__","refs-process","direct-cache","co-trained-models","ont","pilot","neural","run.py","restore-prefix","restore.log","restore-profile","restore-fit.log",
      "diagnostics","qualification","published","publication.log","corrected-diagnostics","corrected-diagnostics.log","import.log","install.log","install2.log","extras.log","runtime.log","qualification.log","diagnostics.log",
      "ORIGINAL-REFERENCES.json","ORIGINAL-RUNTIME.json","ORIGINAL-RETENTION.json","ORIGINAL-RESTORE.json","ORIGINAL-PUBLICATION.json","original_direct.py","original_mouse_inputs.py","original_restore.py","original_publication.py","retain.log",
      "original_references.py","original_runtime.py","original_qualify.py","original_diagnostics.py","original_install.py","original_retain.py","original_cleanup.py"}
    from original_qualify import PROFILES
    allow.update("direct-"+k for k in PROFILES)
    allow.add("direct-fast-onclass")
    assert not set(top)-allow, sorted(set(top)-allow)
    files=[p for p in ROOT.rglob("*") if p.is_file() and not p.is_symlink()]
    assert all(p.stat().st_uid==os.getuid() for p in files)
    assert not any(p.name==".git" for p in ROOT.rglob(".git"))
    n=len(files);logical=sum(p.stat().st_size for p in files)+sum(p.stat().st_size for p in external)
    if not execute:
        print("Preflight passed",n,"stage files and",len(external),"download files")
        return
    start=shutil.disk_usage(ROOT.parent).free
    for p in external:p.unlink()
    shutil.rmtree(ROOT)
    os.sync()
    end=shutil.disk_usage(Path("/tmp")).free
    assert not ROOT.exists() and arc.is_file() and (PREFIX/"bin/python").is_file()
    receipt=dict(status="PASS",publication=commit,removed_root=str(ROOT),removed_top_level=top,
        original_scratch_files=n,removed_optional_download_files=len(external),logical_bytes_removed=logical,
        linux_free_bytes_before=start,linux_free_bytes_after=end,measured_free_bytes_change=end-start,
        finished_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
        preserved_runtime=rt["prefix"],preserved_private_archive=r["private_archive"],
        complete_scientific_readback=True,reverified_reference_generations=len(refs),reference_restore="ORIGINAL-REFERENCES.json")
    save(HOLD/"ORIGINAL-CLEANUP.json",receipt)
    print(json.dumps(receipt))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("publication");p.add_argument("--execute",action="store_true")
    a=p.parse_args();main(a.publication,a.execute)
