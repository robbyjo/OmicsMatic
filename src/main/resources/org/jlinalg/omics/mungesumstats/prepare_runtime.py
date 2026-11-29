"""Explicit opt-in setup of a NEW private original MungeSumstats runtime."""
from pathlib import Path
import argparse,hashlib,json,os,platform,shutil,subprocess,sys,traceback,urllib.request
def pin(p):
 with p.open('rb')as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
def put(p,value):
 with p.open('x')as f:json.dump(value,f,indent=2);f.write('\n')
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 for name in ['manager','prefix','build-root','out']:parser.add_argument('--'+name,type=Path,required=True)
 parser.add_argument('--install',action='store_true');a=parser.parse_args();assets=Path(__file__).resolve().parent
 if not a.out.is_absolute()or a.out.exists():sys.exit('Require absolute NEW --out')
 a.out.mkdir()
 try:
  if platform.system()!='Linux'or platform.machine()!='x86_64':raise RuntimeError('Qualified Linux x86_64 required')
  for p in [a.prefix,a.build_root]:
   if not p.is_absolute()or p.resolve()!=p or p.exists():raise ValueError('Canonical NEW private runtime/build roots required')
  roots=[a.prefix,a.build_root,a.out]
  if any(x==y or x in y.parents or y in x.parents for i,x in enumerate(roots)for y in roots[i+1:]):raise ValueError('Disjoint roots required')
  if not a.manager.is_absolute()or not a.manager.is_file()or not os.access(a.manager,os.X_OK):raise RuntimeError('Existing permitted micromamba executable required')
  source=json.loads((assets/'SOURCE.json').read_bytes());refs=json.loads((assets/'references.json').read_bytes())
  for name,wanted in source['archives'].items():
   if pin(assets/name)!=wanted:raise ValueError('Complete original source archive differs')
  put(a.out/'PLAN.json',dict(status='NEW_PRIVATE_ORIGINAL_MUNGE_RUNTIME_INSTALL_PLAN',prefix=str(a.prefix),build_root=str(a.build_root),manager=str(a.manager),manager_identity=pin(a.manager),dependency_spec=pin(assets/'dependencies-explicit.txt'),references=refs,minimum_free_bytes=80_000_000_000,installation_requested=a.install,existing_runtime_modified=False,scientific_analysis_performed=False))
  if not a.install:print('PLAN ONLY. Review PLAN.json; install only where permitted, using a NEW output and --install.');sys.exit(0)
  if shutil.disk_usage(a.build_root.parent).free<80_000_000_000:raise RuntimeError('At least80GB free required for complete source archives, installation and evidence')
  a.build_root.mkdir();(a.build_root/'tmp').mkdir();(a.build_root/'archives').mkdir()
  env=dict(PATH='/usr/bin:/bin',LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',TMPDIR=str(a.build_root/'tmp'),R_ENVIRON_USER='/dev/null',R_PROFILE_USER='/dev/null',R_MAKEVARS_USER='/dev/null',R_MAKEVARS_SITE='/dev/null',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',CONDA_PKGS_DIRS=str(a.build_root/'pkgs'))
  def run(name,argv):
   folder=a.out/name;folder.mkdir();put(folder/'COMMAND.json',dict(argv=argv,environment=env))
   with(folder/'stdout.txt').open('xb')as o,(folder/'stderr.txt').open('xb')as e:p=subprocess.run(argv,env=env,stdin=subprocess.DEVNULL,stdout=o,stderr=e)
   put(folder/'RESULT.json',dict(exit_code=p.returncode))
   if p.returncode:raise RuntimeError(name+' failed; preserve complete logs/prefix')
  run('exact-dependencies',[str(a.manager),'--no-rc','--root-prefix',str(a.build_root/'mamba-root'),'create','--yes','--prefix',str(a.prefix),'--file',str(assets/'dependencies-explicit.txt'),'--json'])
  env['PATH']=str(a.prefix/'bin')+':/usr/bin:/bin'
  run('original-source',[str(a.prefix/'bin/R'),'CMD','INSTALL','--library='+str(a.prefix/'lib/R/library'),str(assets/'MungeSumstats_1.10.1.tar.gz')])
  for row in refs['references']:
   archive=a.build_root/'archives'/row['archive'];folder=a.out/('reference-'+row['name']);folder.mkdir();sha=hashlib.sha256();md5=hashlib.md5();count=0
   with urllib.request.urlopen(row['url'],timeout=90)as response,archive.open('xb')as f:
    while True:
     raw=response.read(4*1024*1024)
     if not raw:break
     f.write(raw);sha.update(raw);md5.update(raw);count+=len(raw)
     if count>row['bytes']:raise ValueError('Reference grew beyond complete declared size')
   if count!=row['bytes']or sha.hexdigest()!=row['sha256']or md5.hexdigest()!=row['md5']:raise ValueError('Complete original reference archive identity differs')
   put(folder/'ARCHIVE.json',dict(path=str(archive),**pin(archive),md5=md5.hexdigest()))
   run('install-reference-'+row['name'],[str(a.prefix/'bin/R'),'CMD','INSTALL','--library='+str(a.prefix/'lib/R/library'),str(archive)])
  run('prepare-reference-import-health',[str(a.prefix/'bin/Rscript'),'--vanilla',str(assets/'references_prepare.R'),str(a.out/'reference-health')])
  put(a.out/'COMPLETED.json',dict(status='INSTALLED_NEW_ORIGINAL_MUNGESUMSTATS_RUNTIME_BINDING_REQUIRED',required_action='Bind this entire exact profile with bind_runtime.py in a NEW directory. Skip dependent analysis until binding qualifies. Preserve original references, source archives and all logs.',scientific_analysis_performed=False))
 except BaseException as e:
  if isinstance(e,SystemExit)and e.code==0:raise
  put(a.out/'FAILURE.json',dict(status='SKIP3_RUNTIME_NOT_READY',cause=repr(e),required_action='Skip dependent analysis. Keep complete/partial archives, prefix and logs. Ask the administrator for an exact permitted runtime if installation is forbidden; diagnose before a NEW setup. Never refresh old bindings.'));(a.out/'stack.txt').write_text(traceback.format_exc());print('SKIP3: '+str(e),file=sys.stderr);sys.exit(3)
