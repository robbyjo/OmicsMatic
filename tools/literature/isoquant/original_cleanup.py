"""Remove the feature's exact disposable stage after its publication and full readbacks."""
import argparse,hashlib,json,os,shutil,subprocess
from pathlib import Path
from original_runtime import sha,save,RUNTIME
from original_retain import readback
ROOT=Path("/tmp/omicsmatic-isoquant-original-20261208")
SCRIPTS=("cleanup","compare","diagnostics","inputs","profiles","references","restore","retain","runtime","usable")
RECEIPTS=("COMPARISON","DIAGNOSTICS","REFERENCES","RETENTION","RUNTIME")

def readers(root):
    found=set()
    for entry in Path("/proc").glob("[0-9]*"):
        if entry.name==str(os.getpid()):continue
        try:
            if entry.stat().st_uid!=os.getuid():continue
            if any(os.fsencode(root) in arg for arg in (entry/"cmdline").read_bytes().split(b"\0")):found.add(entry.name)
            for link in (entry/"cwd",entry/"exe",*(entry/"fd").iterdir()):
                try:target=link.readlink()
                except OSError:continue
                if target==root or root in target.parents:found.add(entry.name)
        except (FileNotFoundError,PermissionError,ProcessLookupError):continue
    return found

def main(published):
    r=ROOT
    assert r.resolve()==r and r.stat().st_uid==os.getuid()
    names={"original_"+n+".py" for n in SCRIPTS}|{"ORIGINAL-"+n+".json" for n in RECEIPTS}
    names.update(("__pycache__ diagnostics diagnostics.log direct direct-ensembl ensembl-runs.log get-pip.py inputs inputs.log install.log "
                  "isoquant-3.5.0.tar.gz original_references.py.log original_runtime.py.log packaged packaged-runs.log references runs.log usable-statistics usable.log").split())
    items=sorted(r.iterdir())
    assert {p.name for p in items}==names,{p.name for p in items}^names
    files=[]
    for p in r.rglob("*"):
        assert p.stat().st_uid==os.getuid() and not p.is_symlink()
        if p.is_file():files.append(p)
    data={n:json.loads((r/("ORIGINAL-"+n+".json")).read_text()) for n in RECEIPTS}
    assert all(x["status"]=="PASS" for x in data.values())
    assert subprocess.check_output([RUNTIME/"bin/isoquant","--version"],text=True).strip()=="IsoQuant 3.5.0"
    assert sha(RUNTIME/"source/isoquant.py")==data["RUNTIME"]["entry_point_sha256"]
    keep=data["RETENTION"]
    archive=Path(os.path.expandvars(keep["archive"]))
    assert archive.parent.resolve()==Path.home()/".local/share/omicsmatic/isoquant/original" and sha(archive)==keep["archive_sha256"]
    inv=archive.with_name(archive.name+".sha256.json")
    assert sha(inv)==keep["inventory_sha256"]
    index=json.loads(inv.read_text())
    readback(archive,index)
    assert all(sha(r/k)==v for k,v in index.items())
    generations=[]
    for ref in data["REFERENCES"]["references"]:
        addr=ref["uri"]+"#"+ref["generation"]
        local=r/ref["file"] if ref["file"].endswith(".tar.gz") else r/"references"/ref["file"]
        assert sha(local)==ref["sha256"]
        with subprocess.Popen(["gcloud","storage","cat",addr],stdout=subprocess.PIPE) as proc:
            assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==ref["sha256"] and proc.wait()==0
        generations.append(addr)
    active=readers(r)
    assert not active,sorted(active)
    if not published:return
    assert len(published)==40 and all(c in "0123456789abcdef" for c in published)
    dest=archive.parent/"ORIGINAL-CLEANUP.json"
    assert not dest.exists()
    logical=sum(p.stat().st_size for p in files)
    before=shutil.disk_usage(r).free
    for p in items:
        assert p.parent==r and p.name in names and not p.is_symlink()
        if p.is_dir():shutil.rmtree(p)
        else:p.unlink()
    r.rmdir();os.sync()
    after=shutil.disk_usage(r.parent).free
    rec=dict(status="PASS",published=published,removed_root=str(r),removed_entries=sorted(names),files_removed=len(files),
             logical_bytes=logical,free_before=before,free_after=after,measured_free_change=after-before,scratch_absent=not r.exists(),
             private_archive=keep["archive"],private_sha256=keep["archive_sha256"],all_members_reread=len(index),
             verified_gcs_generations=generations,installed_runtime=data["RUNTIME"]["launcher"],active_readers=[])
    save(dest,rec)
    print({k:rec[k] for k in ("files_removed","logical_bytes","measured_free_change")})
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--published");main(parser.parse_args().published)
