"""Verify custody, runtime and owner before retiring the original NicheNet feature scratch."""
import argparse,hashlib,json,os,shutil,subprocess
from pathlib import Path
from original_install import PREFIX,digest,save
from original_retain import readback

ROOT=Path("/tmp/omicsmatic-nichenet-original-20261208")
def readers(root):
    active=set()
    for p in Path("/proc").glob("[0-9]*"):
        if p.name==str(os.getpid()):continue
        try:
            if p.stat().st_uid!=os.getuid():continue
            if any(os.fsencode(root) in arg for arg in (p/"cmdline").read_bytes().split(b"\0")):active.add(p.name)
            for link in [p/"cwd",p/"exe",*(p/"fd").iterdir()]:
                try:target=link.readlink()
                except OSError:continue
                if target==root or root in target.parents:active.add(p.name)
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue
    return active

def main(publication):
    r=ROOT;assert r.resolve()==r and r.stat().st_uid==os.getuid()
    get=lambda f:json.loads((r/f).read_text())
    statuses=["COMPARISON","DIAGNOSTICS","RUNTIME","REFERENCES","RETENTION"]
    reports={n:get("ORIGINAL-"+n+".json") for n in statuses};assert all(v["status"]=="PASS" for v in reports.values())
    tag=reports["COMPARISON"]["jar_sha256"][:12]
    names=set(("control-inputs direct run.R install2.log pkg-cache original_panel.R qualify.log install.log "
       "nichenetr-v2.2.0-official.tar.gz original_direct.R original_qualify.py original_diagnostics.py refs original_references.py "
       "binary-deps.json original_inputs.py diagnostics.log references.log original_install.py nichenetr-v2.2.0.tar.gz input "
       "__pycache__ original_cleanup.py original_retain.py original_restore.py").split())|{"packaged-"+tag,"diagnostic-"+tag}
    names.update("ORIGINAL-"+s+".json" for s in statuses)
    paths=sorted(r.iterdir());assert {p.name for p in paths}==names,{p.name for p in paths}^names
    files=[]
    for p in r.rglob("*"):
        assert not p.is_symlink() and p.stat().st_uid==os.getuid()
        if p.is_file():files.append(p)
    h=reports["RETENTION"];archive=Path(os.path.expandvars(h["archive"]))
    assert archive.parent.resolve()==Path.home()/".local/share/omicsmatic/nichenet/original" and digest(archive)==h["archive_sha256"]
    inventory=archive.with_name(archive.name+".sha256.json");assert digest(inventory)==h["inventory_sha256"]
    members=json.loads(inventory.read_text());readback(archive,members)
    assert all(digest(r/k)==v for k,v in members.items())
    seen=[]
    for p in reports["REFERENCES"]["references"]:
        name=p["uri"].split("/")[-1];src=r/name if name.endswith(".tar.gz") else r/"refs"/name
        assert src.stat().st_size==p["bytes"] and digest(src)==p["sha256"];key=p["uri"]+"#"+p["generation"]
        with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as proc:
            assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==p["sha256"] and proc.wait()==0
        seen.append(key)
    lib=PREFIX/"R-library";assert lib.resolve()==lib and r not in lib.parents
    code='stopifnot(as.character(packageVersion("nichenetr"))=="2.2.0",is.function(nichenetr::predict_ligand_activities),is.function(nichenetr::get_weighted_ligand_target_links),is.function(nichenetr::get_weighted_ligand_receptor_links))'
    subprocess.run(["Rscript","--vanilla","-e",code],env=dict(os.environ,R_LIBS_USER=str(lib)),check=True)
    active=readers(r);assert not active,sorted(active)
    if not publication:return
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    receipt=archive.parent/"ORIGINAL-CLEANUP.json";assert not receipt.exists()
    logical=sum(p.stat().st_size for p in files)
    before=shutil.disk_usage(r).free
    for p in paths:
        assert p.parent==r and p.name in names and not p.is_symlink()
        if p.is_dir():shutil.rmtree(p)
        else:p.unlink()
    r.rmdir();os.sync();after=shutil.disk_usage(r.parent).free
    res=dict(status="PASS",published=publication,removed_root=str(r),removed_entries=sorted(names),
        files_removed=len(files),logical_bytes=logical,free_before=before,free_after=after,measured_free_change=after-before,
        scratch_absent=not r.exists(),private_archive=h["archive"],private_sha256=h["archive_sha256"],all_members_reread=len(members),
        verified_gcs_generations=seen,installed_runtime="$HOME/.local/opt/omicsmatic/nichenet/2.2.0/R-library",active_readers=[])
    save(receipt,res);print({k:res[k] for k in ("files_removed","logical_bytes","measured_free_change")})
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--published");main(parser.parse_args().published)
