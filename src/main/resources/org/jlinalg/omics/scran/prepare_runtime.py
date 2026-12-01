"""Explicit opt-in installation of a NEW complete unmodified private runtime."""
from pathlib import Path
import argparse,hashlib,json,os,platform,shutil,subprocess,sys,traceback
def pin(p):
 with p.open('rb')as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
def put(p,v):
 with p.open('x',encoding='utf-8',newline='\n')as f:json.dump(v,f,indent=2);f.write('\n')
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 for n in ['manager','prefix','build-root','out']:parser.add_argument('--'+n,type=Path,required=True)
 parser.add_argument('--edition',choices=['1.28.2','1.30.2','1.34.0'],required=True)
 parser.add_argument('--install',action='store_true');a=parser.parse_args();assets=Path(__file__).resolve().parent
 if not a.out.is_absolute()or a.out.exists():sys.exit('Require an absolute NEW --out directory')
 a.out.mkdir()
 try:
  if platform.system()!='Linux'or platform.machine()!='x86_64':raise RuntimeError('Qualified Linux x86_64 required')
  for p in [a.prefix,a.build_root]:
   if not p.is_absolute()or p.resolve()!=p or p.exists():raise ValueError('Canonical NEW private runtime/build roots required')
  roots=[a.prefix,a.build_root,a.out]
  if any(x==y or x in y.parents or y in x.parents for i,x in enumerate(roots)for y in roots[i+1:]):raise ValueError('Disjoint canonical roots required')
  if not a.manager.is_absolute()or not a.manager.is_file()or not os.access(a.manager,os.X_OK):raise RuntimeError('Existing permitted micromamba executable required')
  source=json.loads((assets/'SOURCE.json').read_bytes());lock=json.loads((assets/'LOCK.json').read_bytes());profile=lock['editions'][a.edition]
  archive=profile['archives']['scran']['name']
  if source['editions'][a.edition]['archive']!=archive or source['archives'][archive]!={k:profile['archives']['scran'][k]for k in ['bytes','sha256']}:raise ValueError('Selected original edition/source profile differs')
  for name,wanted in source['archives'].items():
   if pin(assets/name)!=wanted:raise ValueError('Complete original source archive differs')
  put(a.out/'PLAN.json',dict(status='NEW_ISOLATED_ORIGINAL_SCRAN_SETUP_PLAN',edition=a.edition,dependency_profile=profile,prefix=str(a.prefix),build_root=str(a.build_root),manager=str(a.manager),manager_identity=pin(a.manager),dependency_spec=pin(assets/'dependencies-explicit.txt'),original_source=source,minimum_free_bytes=30_000_000_000,installation_requested=a.install,existing_runtimes_modified=False,scientific_analysis_performed=False))
  if not a.install:print('PLAN ONLY. Review PLAN.json; install only where permitted, into NEW paths, with --install.');sys.exit(0)
  if shutil.disk_usage(a.build_root.parent).free<30_000_000_000:raise RuntimeError('At least30GB free required for dependencies, source archives, installation and evidence')
  a.build_root.mkdir();(a.build_root/'tmp').mkdir()
  # Bioconductor data-package post-link scripts invoke Rscript while the
  # environment is being created. The new prefix must already be on PATH.
  # This never selects or modifies an existing shared runtime.
  env=dict(PATH=str(a.prefix/'bin')+':/usr/bin:/bin',PREFIX=str(a.prefix),LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',TMPDIR=str(a.build_root/'tmp'),R_ENVIRON_USER='/dev/null',R_PROFILE_USER='/dev/null',R_MAKEVARS_USER='/dev/null',R_MAKEVARS_SITE='/dev/null',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',CONDA_PKGS_DIRS=str(a.build_root/'pkgs'))
  def run(name,argv):
   out=a.out/name;out.mkdir();put(out/'COMMAND.json',dict(argv=argv,environment=env))
   with(out/'stdout.txt').open('xb')as o,(out/'stderr.txt').open('xb')as e:code=subprocess.run(argv,cwd=a.build_root,env=env,stdin=subprocess.DEVNULL,stdout=o,stderr=e).returncode
   put(out/'RESULT.json',dict(exit_code=code))
   if code:raise RuntimeError(name+' failed; preserve the entire original attempt')
  run('exact-dependencies',[str(a.manager),'--no-rc','--root-prefix',str(a.build_root/'mamba-root'),'create','--yes','--prefix',str(a.prefix),'--file',str(assets/'dependencies-explicit.txt'),'--json'])
  env['PATH']=str(a.prefix/'bin')+':/usr/bin:/bin'
  # Explicit conda transactions may invoke a data-package hook before all
  # interpreters are linked. Run the unchanged pinned hook after creation as
  # well; it verifies its pinned archive MD5 and reuses its own exact cache.
  run('original-genomeinfodbdata-post-link',['/bin/bash',str(a.prefix/'bin/installBiocDataPackage.sh'),'genomeinfodbdata-1.2.13'])
  run('complete-data-dependency-import-check',[str(a.prefix/'bin/Rscript'),'--vanilla','-e','stopifnot(requireNamespace("GenomeInfoDbData",quietly=TRUE))'])
  for dependency in profile['source_dependency_install_order']:
   original=profile['archives'][dependency]
   run('original-dependency-'+dependency,[str(a.prefix/'bin/R'),'CMD','INSTALL','--library='+str(a.prefix/'lib/R/library'),str(assets/original['name'])])
  run('original-source',[str(a.prefix/'bin/R'),'CMD','INSTALL','--library='+str(a.prefix/'lib/R/library'),str(assets/archive)])
  run('complete-original-import-check',[str(a.prefix/'bin/Rscript'),'--vanilla',str(assets/'probe.R'),str(assets/'LOCK.json'),a.edition,str(assets/archive),str(a.out/'complete-original-import-check')])
  put(a.out/'COMPLETED.json',dict(status='INSTALLED_EXACT_ORIGINAL_SCRAN_RUNTIME_BINDING_REQUIRED',edition=a.edition,required_action='Bind the complete unchanged runtime into a NEW directory before analysis. Keep all archives, evidence and required runtimes.',scientific_analysis_performed=False,whole_goal_complete=False))
 except BaseException as e:
  if isinstance(e,SystemExit)and e.code==0:raise
  put(a.out/'FAILURE.json',dict(status='SKIP3_RUNTIME_NOT_READY',cause=repr(e),required_action='Skip dependent analysis. Keep the complete/partial archives, prefix and logs. Ask the administrator for the exact permitted profile if installation is forbidden; diagnose before a NEW setup. Never refresh old bindings.'))
  (a.out/'stack.txt').write_text(traceback.format_exc());print('SKIP3: '+str(e),file=sys.stderr);sys.exit(3)
