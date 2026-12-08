"""Verify custody and retire only the original SpaGE task directory after publication."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from original_references import sha,save
from original_retain import readback

STAGE=Path("/tmp/omicsmatic-spage-original-20261208")
ALLOWED=set("""ORIGINAL-COMPARISON.json ORIGINAL-DIAGNOSTICS.json ORIGINAL-PILOT.json ORIGINAL-REFERENCES.json
ORIGINAL-RUNTIME.json ORIGINAL-TUTORIAL.json ORIGINAL-RETENTION.json SpaGE-7533cbf2275c3049561e8a17b9f7866e0e324743.tar.gz
SpaGE-edd0fb7086eca791c6589020893eb4f034b195c7.tar.gz SpaGE-Datasets.zip __pycache__ compatibility.log
diag.log diagnostics-8aa0756fa5e3 direct direct.log direct2.log direct3.log download.log inputs.log install.log
notebook.log original_cleanup.py original_diagnostics.py original_direct.py original_inputs.py original_install.py
original_notebook.py original_qualify.py original_references.py original_retain.py original_runtime.py
packaged packaged-8aa0756fa5e3 paper pilot pip-cache qual2.log qualification.log references.log run.py runtime.log source tutorial zenodo.json""".split())

def agents_using_stage(stage):
    hits=[]
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try:
            if proc.stat().st_uid!=os.getuid():continue
            for handle in [proc/"cwd",proc/"exe",*(proc/"fd").iterdir()]:
                try:target=handle.readlink()
                except (PermissionError,FileNotFoundError,OSError):continue
                if target==stage or stage in target.parents:
                    hits.append(proc.name);break
            command=(proc/"cmdline").read_bytes().split(b"\0")
            if any(os.fsencode(stage) in arg for arg in command):hits.append(proc.name)
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
    return sorted(set(hits))

def main(publication):
    d=STAGE;assert d.parent==Path("/tmp") and d.resolve()==d and d.stat().st_uid==os.getuid()
    paths=sorted(d.iterdir());assert {p.name for p in paths}==ALLOWED,({p.name for p in paths}^ALLOWED)
    def git(*args):return subprocess.check_output(["git","-C",d/"source",*args],text=True).strip()
    pin="edd0fb7086eca791c6589020893eb4f034b195c7"
    assert git("rev-parse","HEAD")==pin and not git("status","--porcelain","--untracked-files=all")
    assert git("worktree","list","--porcelain").count("worktree ")==1 and not (d/"source/.git/MERGE_HEAD").exists()
    assert git("ls-remote","origin","refs/heads/master").split()[0]==pin
    assert git("rev-parse","HEAD^")=="7533cbf2275c3049561e8a17b9f7866e0e324743"
    def receipt(name):return json.loads((d/("ORIGINAL-"+name+".json")).read_text())
    records=receipt("REFERENCES")["references"]
    for ref in records:
        f=d/ref["object"].rsplit("/",1)[1];assert f.stat().st_size==ref["bytes"] and sha(f)==ref["sha256"]
        with subprocess.Popen(["gcloud","storage","cat",ref["object"]+"#"+ref["generation"]],stdout=subprocess.PIPE) as p:
            checksum=hashlib.file_digest(p.stdout,"sha256").hexdigest()
            assert p.wait()==0 and checksum==ref["sha256"]
    retained=receipt("RETENTION");archive=Path(os.path.expandvars(retained["archive"]))
    assert archive.parent.resolve()==Path.home()/".local/share/omicsmatic/spage/tutorial"
    inventory=archive.with_name(archive.name+".sha256.json")
    assert sha(archive)==retained["sha256"] and sha(inventory)==retained["manifest_sha256"]
    members=json.loads(inventory.read_text());readback(archive,members)
    assert all(sha(d/name)==digest for name,digest in members.items())
    prefix=Path.home()/".local/opt/omicsmatic/spage"
    for release,mods in receipt("RUNTIME")["file_sha256"].items():
        assert all(sha(prefix/release/"SpaGE"/name)==expected for name,expected in mods.items())
        subprocess.run([prefix/"runtime/bin/python","-c","from SpaGE.main import SpaGE"],cwd=Path.home(),
                       env=dict(os.environ,PYTHONPATH=str(prefix/release),PYTHONDONTWRITEBYTECODE="1"),check=True)
    assert not agents_using_stage(d),"Live reader still uses original scratch"
    items=[p for p in d.rglob("*") if p.is_file() and not p.is_symlink()]
    assert all(f.lstat().st_uid==os.getuid() for f in items)
    logical=sum(p.stat().st_size for p in items)
    receipt_file=archive.parent/"ORIGINAL-CLEANUP.json"
    if not publication:print("Checked",len(items),"disposable staging files and",len(members),"retained members");return
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    assert not receipt_file.exists()
    before=shutil.disk_usage(d).free
    for path in paths:
        assert path.parent==STAGE and path.name in ALLOWED and not path.is_symlink()
        if path.is_dir():shutil.rmtree(path)
        else:path.unlink()
    d.rmdir();os.sync();after=shutil.disk_usage("/tmp").free
    report=dict(status="PASS",publication=publication,removed_root=str(d),removed_entries=sorted(ALLOWED),
        logical_file_bytes=logical,removed_regular_files=len(items),free_before=before,free_after=after,measured_free_change=after-before,
        preserved_archive=retained["archive"],preserved_archive_sha256=retained["sha256"],fully_verified_members=len(members),
        three_reference_generations_reread=[r["object"]+"#"+r["generation"] for r in records],
        runtime="$HOME/.local/opt/omicsmatic/spage",runtime_imports=["upstream","p009"],
        temporary_source_checkout=dict(head=pin,upstream_branch="origin/master",clean=True,linked_worktrees=0),
        active_source_consumers=[],scratch_absent=not d.exists())
    save(receipt_file,report);print(json.dumps({k:report[k] for k in ("logical_file_bytes","removed_regular_files","measured_free_change","scratch_absent")}))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--published");main(p.parse_args().published)
