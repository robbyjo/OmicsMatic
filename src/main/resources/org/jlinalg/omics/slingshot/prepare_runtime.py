"""Explicit NEW private runtime setup. Never invoked by an analysis request."""
from pathlib import Path
import argparse,hashlib,json,os,platform,subprocess,sys,time,traceback
def pin(p):
 h=hashlib.sha256()
 with p.open('rb')as f:
  for raw in iter(lambda:f.read(1048576),b''):h.update(raw)
 return dict(bytes=p.stat().st_size,sha256=h.hexdigest())
def put(p,value):
 with p.open('x')as f:json.dump(value,f,indent=2);f.write('\n')
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 for name in ['manager','prefix','build-root','out']:parser.add_argument('--'+name,required=True,type=Path)
 parser.add_argument('--install',action='store_true');args=parser.parse_args();assets=Path(__file__).resolve().parent
 if not args.out.is_absolute()or args.out.exists():sys.exit('Require an absolute NEW --out directory')
 args.out.mkdir()
 try:
  if platform.system()!='Linux'or platform.machine()!='x86_64':raise RuntimeError('Qualified Linux x86_64 required')
  for path in [args.prefix,args.build_root]:
   if not path.is_absolute()or path.exists()or path.resolve()!=path:raise ValueError('Canonical NEW private runtime/build paths required')
  roots=[args.prefix,args.build_root,args.out]
  if any(a in b.parents or b in a.parents or a==b for i,a in enumerate(roots)for b in roots[i+1:]):raise ValueError('Runtime, build and evidence paths must be disjoint')
  if not args.manager.is_absolute()or not args.manager.is_file()or not os.access(args.manager,os.X_OK):raise RuntimeError('Existing permitted executable micromamba required')
  source=json.loads((assets/'SOURCE.json').read_bytes())
  for name,wanted in source['archives'].items():
   if pin(assets/name)!=wanted:raise ValueError('Bundled complete original source differs: '+name)
  plan=dict(status='PREPARED_NEW_PRIVATE_ORIGINAL_SLINGSHOT_RUNTIME',prefix=str(args.prefix),build_root=str(args.build_root),manager=str(args.manager),manager_identity=pin(args.manager),dependency_spec=pin(assets/'dependencies-explicit.txt'),source_archives=source['archives'],installation_requested=args.install,system_R_or_Python_modified=False,old_runtime_or_binding_refreshed=False,scientific_analysis_performed=False)
  put(args.out/'PLAN.json',plan)
  if not args.install:print('SETUP PLAN ONLY: rerun in a NEW output with --install only where permitted');sys.exit(0)
  args.build_root.mkdir();(args.build_root/'tmp').mkdir()
  env=dict(PATH='/usr/bin:/bin',LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',TMPDIR=str(args.build_root/'tmp'),R_ENVIRON_USER='/dev/null',R_PROFILE_USER='/dev/null',R_MAKEVARS_USER='/dev/null',R_MAKEVARS_SITE='/dev/null',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',CONDA_PKGS_DIRS=str(args.build_root/'pkgs'))
  def run(name,argv):
   out=args.out/name;out.mkdir();put(out/'COMMAND.json',dict(argv=argv,environment=env));start=time.monotonic()
   with(out/'stdout.txt').open('xb')as o,(out/'stderr.txt').open('xb')as e:
    child=subprocess.Popen(argv,stdin=subprocess.DEVNULL,stdout=o,stderr=e,env=env);put(out/'PROCESS.json',dict(pid=child.pid));code=child.wait()
   put(out/'RESULT.json',dict(exit_code=code,elapsed_seconds=time.monotonic()-start))
   if code:raise RuntimeError(name+' failed; inspect retained stdout/stderr')
  run('create-exact-dependencies',[str(args.manager),'--no-rc','--root-prefix',str(args.build_root/'mamba-root'),'create','--yes','--prefix',str(args.prefix),'--file',str(assets/'dependencies-explicit.txt'),'--json'])
  env['PATH']=str(args.prefix/'bin')+':/usr/bin:/bin'
  for name in ['sparseMatrixStats_1.14.0.tar.gz','DelayedMatrixStats_1.24.0.tar.gz','princurve_2.1.6.tar.gz','TrajectoryUtils_1.10.1.tar.gz','slingshot_2.10.0.tar.gz']:
   run('install-original-'+name,[str(args.prefix/'bin/R'),'CMD','INSTALL','--library='+str(args.prefix/'lib/R/library'),str(assets/name)])
   if pin(assets/name)!=source['archives'][name]:raise ValueError('Original source changed during install')
  run('prepare-graphics-in-new-unbound-prefix',[str(args.prefix/'bin/Rscript'),'--vanilla',str(assets/'graphics_prepare.R'),str(args.out)])
  put(args.out/'COMPLETED.json',dict(status='INSTALLED_NEW_ORIGINAL_RUNTIME_BINDING_STILL_REQUIRED',required_action='Graphics/font caches were prepared before binding. Use bind_runtime.py with LOCK.json and a NEW binding directory. Keep this entire setup and any failed attempts. Skip dependent analysis until qualification succeeds.',scientific_analysis_performed=False))
  print('Installed NEW private runtime; original-source binding is still required')
 except Exception as e:
  put(args.out/'FAILURE.json',dict(status='SKIP3_RUNTIME_SETUP_UNAVAILABLE',cause=repr(e),required_action='Skip dependent analysis. Keep the failed prefix, original archives and logs. Ask the administrator to permit installation or supply the exact private profile, then diagnose and try a NEW output/prefix; do not mutate old bindings.'));(args.out/'failure-stack.txt').write_text(traceback.format_exc());print('SKIP3: '+str(e)+'; read '+str(args.out/'FAILURE.json'),file=sys.stderr);sys.exit(3)
