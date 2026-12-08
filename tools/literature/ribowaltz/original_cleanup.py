"""Retire the owned original stage after publication and full archive, reference and ownership checks."""
import argparse,hashlib,json,os,shutil,subprocess
from pathlib import Path
from original_runtime import PINS,PREFIX,sha,save
from original_retain import readback
from original_qualify import NAMES
ROOT=Path("/tmp/omicsmatic-ribowaltz-original-20261208")
def readers(r):
 found=set()
 for d in Path("/proc").glob("[0-9]*"):
  if d.name==str(os.getpid()):continue
  try:
   if d.stat().st_uid!=os.getuid():continue
   if any(os.fsencode(r) in arg for arg in (d/"cmdline").read_bytes().split(b"\0")):found.add(d.name)
   for link in [d/"cwd",d/"exe",*(d/"fd").iterdir()]:
    try:target=link.readlink()
    except OSError:continue
    if target==r or r in target.parents:found.add(d.name)
  except (FileNotFoundError,PermissionError,ProcessLookupError):continue
 return found
def main(published):
 r=ROOT;assert r.resolve()==r and r.stat().st_uid==os.getuid()
 get=lambda n:json.loads((r/n).read_text())
 rec=get("ORIGINAL-COMPARISON.json");tag=rec["jar_sha256"][:12]
 names=set(("inputs direct run.R install.log runtime-deps yeast-build yeast-refs mouse-read-coordinates.sam worker-pilot "
  "worker-complete yeast.log yeast-provenance.json control-inputs __pycache__ qualify.log diagnostics.log runtime.log references.log "
  "riboWaltz-v2.0.tar.gz original_direct.R original_bam.py original_yeast.py original_runtime.py original_references.py original_diagnostics.py "
  "original_qualify.py original_retain.py original_cleanup.py").split()) | {n+".log" for n in NAMES}
 names.update(["riboWaltz-"+PINS[1][3],"packaged-"+tag,"diagnostic-"+tag])
 for status in ["COMPARISON","DIAGNOSTICS","RUNTIME","REFERENCES","RETENTION"]:
  path="ORIGINAL-"+status+".json";assert get(path)["status"]=="PASS";names.add(path)
 entries=sorted(r.iterdir());assert {i.name for i in entries}==names,{i.name for i in entries}^names
 files=[]
 for f in r.rglob("*"):
  assert not f.is_symlink() and f.stat().st_uid==os.getuid()
  if f.is_file():files.append(f)
 keep=get("ORIGINAL-RETENTION.json");archive=Path(os.path.expandvars(keep["archive"]));assert archive.parent.resolve()==Path.home()/".local/share/omicsmatic/ribowaltz/original"
 assert sha(archive)==keep["archive_sha256"];idx=archive.with_name(archive.name+".sha256.json");assert sha(idx)==keep["inventory_sha256"]
 index=json.loads(idx.read_text());readback(archive,index);assert all(sha(r/k)==v for k,v in index.items())
 gens=[]
 for ref in get("ORIGINAL-REFERENCES.json")["references"]:
  uri=ref["uri"]+"#"+ref["generation"];assert sha(r/ref["local"])==ref["sha256"]
  with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as proc:
   assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==ref["sha256"] and proc.wait()==0
  gens.append(uri)
 subprocess.run(["Rscript","--vanilla","-e",'stopifnot(as.character(packageVersion("riboWaltz"))=="2.0",is.function(riboWaltz::psite_info),is.function(GenomicFeatures::makeTxDbFromGFF))'],env=dict(os.environ,R_LIBS_USER=str(PREFIX)),check=True)
 active=readers(r);assert not active,sorted(active)
 if not published:return
 assert len(published)==40 and all(ch in "0123456789abcdef" for ch in published)
 dest=archive.parent/"ORIGINAL-CLEANUP.json";assert not dest.exists()
 logical=sum(f.stat().st_size for f in files);before=shutil.disk_usage(r).free
 for p in entries:
  assert p.parent==r and p.name in names and not p.is_symlink()
  if p.is_dir():shutil.rmtree(p)
  else:p.unlink()
 r.rmdir();os.sync();after=shutil.disk_usage(r.parent).free
 result=dict(status="PASS",published=published,scratch_absent=not r.exists(),removed_root=str(r),removed_entries=sorted(names),files_removed=len(files),
  logical_bytes=logical,free_before=before,free_after=after,measured_free_change=after-before,private_archive=keep["archive"],private_sha256=keep["archive_sha256"],
  all_members_reread=len(index),verified_gcs_generations=gens,installed_runtime="$HOME/.local/opt/omicsmatic/ribowaltz/2.0/R-library",active_readers=[])
 save(dest,result);print({k:result[k] for k in ("files_removed","logical_bytes","measured_free_change")})
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--published");main(p.parse_args().published)
