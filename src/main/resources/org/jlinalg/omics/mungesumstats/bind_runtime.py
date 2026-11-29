"""Bind an existing unchanged permitted private R/MungeSumstats runtime. Never install/refresh."""
from pathlib import Path
import hashlib,json,os,platform,subprocess,sys,traceback
def pin(p):
 h=hashlib.sha256();n=0
 with Path(p).open('rb')as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b);n+=len(b)
 return dict(bytes=n,sha256=h.hexdigest())
def put(p,v):
 with Path(p).open('xb')as f:f.write((json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode())
def inventory(home):
 rows={}
 for root,dirs,files in os.walk(home,followlinks=False):
  for name in sorted(dirs+files):
   p=Path(root)/name;rel=p.relative_to(home).as_posix()
   if p.is_symlink():
    if home not in p.resolve(strict=True).parents:raise ValueError('Runtime link escapes contained private root: '+rel)
    rows[rel]=dict(kind='symlink',target=os.readlink(p))
   elif p.is_dir():rows[rel]=dict(kind='directory',mode=p.stat().st_mode&511)
   elif p.is_file():rows[rel]=dict(kind='file',mode=p.stat().st_mode&511,**pin(p))
   else:raise ValueError('Nonregular original runtime member: '+rel)
 return rows
if __name__=='__main__':
 if len(sys.argv)!=6:sys.exit('Usage: python3 bind_runtime.py LOCK.json EDITION PRIVATE_RUNTIME_HOME RSCRIPT NEW_BINDING_DIRECTORY')
 lockpath=Path(sys.argv[1]).resolve(strict=True);edition=sys.argv[2];home=Path(sys.argv[3]);rscript=Path(sys.argv[4]);out=Path(sys.argv[5]);out.mkdir()
 try:
  if platform.system()!='Linux'or platform.machine()!='x86_64':raise RuntimeError('SKIP3: qualified Linux x86_64 required')
  if not home.is_absolute()or home.resolve(strict=True)!=home or home not in rscript.resolve(strict=True).parents:raise ValueError('Canonical contained private R runtime required')
  lock=json.loads(lockpath.read_bytes());expected=lock['editions'][edition];archive=lockpath.parent/expected['archives']['mungesumstats']['name']
  for row in expected['archives'].values():
   if pin(lockpath.parent/row['name'])!={k:row[k]for k in ['bytes','sha256']}:raise ValueError('Original source archive differs')
  before=inventory(home)
  env=dict(PATH=str(rscript.parent)+':/usr/bin:/bin',LC_ALL='C.UTF-8',LANG='C.UTF-8',TZ='UTC',R_ENVIRON_USER='/dev/null',R_PROFILE_USER='/dev/null',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',TMPDIR=str(out))
  argv=[str(rscript),'--vanilla',str(lockpath.parent/'probe.R'),str(lockpath),edition,str(archive),str(out)]
  put(out/'COMMAND.json',dict(argv=argv,environment=env))
  with(out/'probe.stdout').open('xb')as o,(out/'probe.stderr').open('xb')as e:p=subprocess.run(argv,cwd=out,env=env,stdin=subprocess.DEVNULL,stdout=o,stderr=e,timeout=300)
  if p.returncode:raise RuntimeError('SKIP3: original source/import profile unavailable; inspect probe.stderr')
  health=json.loads((out/'probe.json').read_bytes())
  if inventory(home)!=before:raise ValueError('Original runtime payload changed during probe; keep evidence and diagnose before a NEW binding')
  host={}
  for name in health['probe_loaded_files']+['/usr/bin/setsid','/usr/bin/prlimit']:
   f=Path(name).resolve(strict=True)
   if home not in f.parents:host[str(f)]=dict(mode=f.stat().st_mode&511,**pin(f))
  # Hash the interpreter's dynamic host closure as well as actual probe mappings.
  for executable in [home/'lib/R/bin/exec/R',Path('/usr/bin/setsid'),Path('/usr/bin/prlimit')]:
   p=subprocess.run(['/usr/bin/ldd',str(executable)],env=dict(PATH='/usr/bin:/bin',LC_ALL='C'),capture_output=True)
   if b'not found'in p.stdout:raise RuntimeError('SKIP3: native runtime library missing')
   for word in p.stdout.decode().replace('=>',' ').split():
    if word.startswith('/'):
     f=Path(word).resolve(strict=True)
     if home not in f.parents:host[str(f)]=dict(mode=f.stat().st_mode&511,**pin(f))
  put(out/'runtime-binding.json',dict(kind='BOUND_ORIGINAL_MUNGESUMSTATSR_R_WORKFLOW',edition=edition,rscript=str(rscript),runtime_home=str(home),profile=pin(lockpath),binder=pin(Path(__file__)),probe=pin(out/'probe.json'),probe_assets={n:pin(lockpath.parent/n)for n in ['probe.R','original_guard.R','CHAIN-SOURCE.json']},runtime_files=before,host_files=host,installation_performed=False,old_reports_refreshed=False))
  put(out/'COMPLETED.json',dict(status='PASS_EXISTING_ORIGINAL_MUNGESUMSTATS_RUNTIME_BINDING',edition=edition,analysis_performed=False));print('BOUND_ORIGINAL_MUNGESUMSTATS',edition,len(before),len(host))
 except BaseException as e:
  put(out/'FAILURE.json',dict(status='SKIP3_RUNTIME_NOT_BOUND',cause=repr(e),required_action='Read probe.stderr. Prepare the exact permitted unchanged package/dependency profile in an isolated private runtime and bind into a NEW directory. Keep this failed attempt; skip dependent analysis.'))
  (out/'failure-stack.txt').write_text(traceback.format_exc());raise
