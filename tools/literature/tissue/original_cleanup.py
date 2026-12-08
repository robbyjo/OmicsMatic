"""Retire this one private original staging tree after coordinated publication and readback."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
from original_qualify import sha,save
from original_retain import readback

ROOT=Path("/tmp/omicsmatic-tissue-original-20261208")
NAMES=set("""ORIGINAL-COMPARISON.json ORIGINAL-DIAGNOSTICS.json ORIGINAL-REFERENCES.json ORIGINAL-RUNTIME.json ORIGINAL-RETENTION.json
PILOT-COMPARISON.json PILOT-DIAGNOSTICS.json TISSUE-ffc35998004ecf44eaf2aedf774c2f6a2292e7b9.tar.gz
__pycache__ diag.log direct direct-p009-full.log direct-p009-small.log direct-release-full.log direct-seeded direct.log
inputs.log install.log numba-cache original_cleanup.py original_diagnostics.py original_direct.py original_inputs.py original_install.py
original_qualify.py original_references.py original_retain.py original_runtime.py package.log paper pip-cache
references.log references2.log rng-p009-full.log rng-release-full.log rng-replay run.py seeded-p009-full.log
seeded-p009-small.log seeded-p009-uniform.log seeded-release-full.log seeded-release-small.log
seeded-release-weighted-graph.log seeded.log smoke-1.0.1 smoke-p009 source tissue_sc-1.0.1-py2.py3-none-any.whl
tutorial tutorial-seeded wheel""".split())

def active(d):
    hits=set()
    for p in Path("/proc").glob("[0-9]*"):
        if p.name==str(os.getpid()):continue
        try:
            if p.stat().st_uid!=os.getuid():continue
            if any(os.fsencode(d) in v for v in (p/"cmdline").read_bytes().split(b"\0")):hits.add(p.name)
            for link in [p/"cwd",p/"exe",*(p/"fd").iterdir()]:
                try:target=link.readlink()
                except OSError:continue
                if target==d or d in target.parents:hits.add(p.name);break
        except (ProcessLookupError,PermissionError,FileNotFoundError):continue
    return hits

def main(publication):
    d=ROOT;assert d.resolve()==d and d.parent==Path("/tmp") and d.stat().st_uid==os.getuid()
    def get(n):return json.loads((d/n).read_text())
    comp=get("ORIGINAL-COMPARISON.json");pilot=get("PILOT-COMPARISON.json")
    keys={x["jar_sha256"][:12] for x in [comp,pilot]}
    allowed=NAMES|{p+k for p in ["diagnostic-","packaged-"] for k in keys}
    if len(keys)>1:allowed.update(["final-package.log","final-diag.log"])
    paths=sorted(d.iterdir());assert {p.name for p in paths}==allowed,({p.name for p in paths}^allowed)
    def git(*args):return subprocess.check_output(["git","-C",d/"source",*args],text=True).strip()
    head=git("rev-parse","HEAD")
    assert head=="2dd4bd2f5fbb7edcd827c7bea3db8b4108f2e3bf" and not git("status","--porcelain","--untracked-files=all")
    assert git("worktree","list","--porcelain").count("worktree ")==1 and not (d/"source/.git/MERGE_HEAD").exists()
    assert git("ls-remote","origin","refs/heads/master").split()[0]==head
    data=get("ORIGINAL-RETENTION.json");archive=Path(os.path.expandvars(data["archive"]))
    assert archive.parent.resolve()==Path.home()/".local/share/omicsmatic/tissue/original"
    index=archive.with_name(archive.name+".sha256.json");assert sha(archive)==data["archive_sha256"] and sha(index)==data["inventory_sha256"]
    members=json.loads(index.read_text());readback(archive,members);assert all(sha(d/k)==v for k,v in members.items())
    refs=get("ORIGINAL-REFERENCES.json")["references"];objects=[]
    for ref in refs:
        f=d/ref["uri"].rsplit("/",1)[1];assert sha(f)==ref["sha256"] and f.stat().st_size==ref["bytes"]
        key=ref["uri"]+"#"+ref["generation"];objects.append(key)
        with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as proc:
            value=hashlib.file_digest(proc.stdout,"sha256").hexdigest();assert proc.wait()==0 and value==ref["sha256"]
    prefix=Path.home()/".local/opt/omicsmatic/tissue"
    for release,mods in get("ORIGINAL-RUNTIME.json")["source_module_hashes"].items():
        assert all(sha(prefix/release/"tissue"/p)==check for p,check in mods.items())
        subprocess.run([prefix/"runtime/bin/python","-c","from tissue import main,downstream"],cwd=Path.home(),
            env=dict(os.environ,PYTHONPATH=str(prefix/release),PYTHONDONTWRITEBYTECODE="1",OPENBLAS_NUM_THREADS="1",MPLBACKEND="Agg"),check=True)
    hits=active(d);assert not hits,sorted(hits)
    files=[p for p in d.rglob("*") if p.is_file() and not p.is_symlink()]
    assert all(p.lstat().st_uid==os.getuid() for p in files)
    size=sum(p.stat().st_size for p in files)
    print("Verified",len(files),"verified disposable files and",len(members),"science archive members",flush=True)
    if not publication:return
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    result_path=archive.parent/"ORIGINAL-CLEANUP.json";assert not result_path.exists()
    before=shutil.disk_usage(d).free
    for p in paths:
        assert p.parent==d and p.name in allowed and not p.is_symlink()
        if p.is_dir():shutil.rmtree(p)
        else:p.unlink()
    d.rmdir();os.sync();after=shutil.disk_usage("/tmp").free
    report=dict(status="PASS",publication=publication,removed_root=str(d),removed_entries=sorted(allowed),logical_bytes=size,
        files_removed=len(files),free_before=before,free_after=after,measured_free_change=after-before,scratch_absent=not d.exists(),
        private_archive=data["archive"],private_sha256=data["archive_sha256"],all_members_reread=len(members),
        verified_gcs_generations=objects,source_checkout=dict(head=head,remote_branch="origin/master",clean=True,linked_worktrees=0),
        installed_prefix="$HOME/.local/opt/omicsmatic/tissue",verified_software=["p009","1.0.1"],active_readers=[])
    save(result_path,report);print(json.dumps({k:report[k] for k in ["files_removed","logical_bytes","measured_free_change","scratch_absent"]}))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--published");main(p.parse_args().published)
