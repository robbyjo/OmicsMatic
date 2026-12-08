"""After publication and release by all consumers, retire precisely the owned original LCV stage."""
import argparse,hashlib,json,os,shutil,subprocess
from pathlib import Path
from original_runtime import PREFIX,HASHES,sha,save
from original_retain import readback

ROOT=Path("/tmp/omicsmatic-lcv-original-20261208")
def readers(root):
    hits=set()
    for p in Path("/proc").glob("[0-9]*"):
        if p.name==str(os.getpid()):continue
        try:
            if p.stat().st_uid!=os.getuid():continue
            if any(os.fsencode(root) in arg for arg in (p/"cmdline").read_bytes().split(b"\0")):hits.add(p.name)
            for link in [p/"cwd",p/"exe",*(p/"fd").iterdir()]:
                try:target=link.readlink()
                except OSError:continue
                if target==root or root in target.parents:hits.add(p.name)
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue
    return hits
def main(publication):
    r=ROOT;assert r.resolve()==r and r.stat().st_uid==os.getuid()
    get=lambda s:json.loads((r/s).read_text())
    tag=get("ORIGINAL-COMPARISON.json")["jar_sha256"][:12]
    names=set(("refs input control-inputs worker-controls direct inputs.json run.R __pycache__ "
        "original_inputs.py original_direct.R original_references.py original_runtime.py original_qualify.py original_diagnostics.py "
        "original_retain.py original_cleanup.py ORIGINAL-COMPARISON.json ORIGINAL-DIAGNOSTICS.json ORIGINAL-RUNTIME.json "
        "ORIGINAL-RETENTION.json ORIGINAL-REFERENCES.json").split())|{"packaged-"+tag,"diagnostic-"+tag}
    pilot=get("PILOT-COMPARISON.json")["jar_sha256"][:12]
    names.update(["packaged-"+pilot,"diagnostic-"+pilot,"PILOT-COMPARISON.json","PILOT-DIAGNOSTICS.json","PILOT-RETENTION.json"])
    paths=sorted(r.iterdir());assert set(p.name for p in paths)==names, set(p.name for p in paths)^names
    for p in r.rglob("*"):assert not p.is_symlink() and p.stat().st_uid==os.getuid()
    v=get("ORIGINAL-RETENTION.json");archive=Path(os.path.expandvars(v["archive"]))
    assert archive.parent.resolve()==Path.home()/".local/share/omicsmatic/lcv/original" and sha(archive)==v["archive_sha256"]
    index=archive.with_name(archive.name+".sha256.json");assert sha(index)==v["inventory_sha256"]
    members=json.loads(index.read_text());readback(archive,members);assert all(sha(r/k)==h for k,h in members.items())
    prior=get("PILOT-RETENTION.json");pilot_archive=Path(os.path.expandvars(prior["archive"]));assert sha(pilot_archive)==prior["archive_sha256"]
    pilot_index=pilot_archive.with_name(pilot_archive.name+".sha256.json");assert sha(pilot_index)==prior["inventory_sha256"]
    readback(pilot_archive,json.loads(pilot_index.read_text()))
    refs=get("ORIGINAL-REFERENCES.json")["references"];gens=[]
    for ref in refs:
        key=ref["uri"]+"#"+ref["generation"]
        with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as read:
            assert hashlib.file_digest(read.stdout,"sha256").hexdigest()==ref["sha256"] and read.wait()==0
        assert sha(r/"refs"/ref["uri"].split("/")[-1])==ref["sha256"];gens.append(key)
    assert all(sha(PREFIX/k)==v for k,v in HASHES.items())
    subprocess.run(["Rscript","--vanilla","-e",'source("RunLCV.R");source("MomentFunctions.R");stopifnot(is.function(RunLCV))'],cwd=PREFIX,check=True)
    active=readers(r);assert not active,sorted(active)
    if not publication:return
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    receipt=archive.parent/"ORIGINAL-CLEANUP.json";assert not receipt.exists()
    files=[p for p in r.rglob("*") if p.is_file()];logical=sum(p.stat().st_size for p in files)
    before=shutil.disk_usage(r).free
    for p in paths:
        assert p.parent==r and p.name in names and not p.is_symlink()
        if p.is_dir():shutil.rmtree(p)
        else:p.unlink()
    r.rmdir();os.sync();after=shutil.disk_usage(r.parent).free
    result=dict(status="PASS",published=publication,removed_root=str(r),removed_entries=sorted(names),files_removed=len(files),
        logical_bytes=logical,free_before=before,free_after=after,measured_free_change=after-before,scratch_absent=not r.exists(),
        private_archive=v["archive"],private_sha256=v["archive_sha256"],all_members_reread=len(members),verified_gcs_generations=gens,
        pilot_archive_sha256=prior["archive_sha256"],pilot_members_reread=prior["members"],
        installed_runtime="$HOME/.local/opt/omicsmatic/lcv/"+PREFIX.parent.name+"/R",active_readers=[])
    save(receipt,result);print({k:result[k] for k in ("files_removed","logical_bytes","measured_free_change")})
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--published");main(p.parse_args().published)
