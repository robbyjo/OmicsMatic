#!/usr/bin/env python3
"""Bind a NEW report to the exact original Juicer CPU runtime. Never install or refresh."""
from pathlib import Path
import argparse,datetime,hashlib,json,os,platform,subprocess,sys,traceback
def pin(path):
 h=hashlib.sha256();n=0
 with path.open('rb')as f:
  for raw in iter(lambda:f.read(8388608),b''):h.update(raw);n+=len(raw)
 return dict(bytes=n,sha256=h.hexdigest())
def put(path,value):
 with path.open('x',encoding='utf-8',newline='\n')as f:json.dump(value,f,indent=2);f.write('\n')
def canonical(value):
 p=Path(value);assert p.is_absolute()and p==p.resolve(strict=True),'Explicit canonical physical path required: '+value
 return p
def population(root):
 files={};links={};directories=[]
 for parent,dirs,names in os.walk(root,followlinks=False):
  for n in list(dirs)+names:
   path=Path(parent)/n;relative=path.relative_to(root).as_posix()
   if path.is_symlink():links[relative]=os.readlink(path)
   elif path.is_dir():directories.append(relative)
   elif path.is_file():files[relative]=dict(**pin(path),mode=path.stat().st_mode&0o777)
   else:raise AssertionError('Unqualified runtime object: '+str(path))
 return files,links,sorted(directories)
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--runtime-home',required=True);parser.add_argument('--locale-home',required=True);parser.add_argument('--bwa',required=True);parser.add_argument('--out',required=True);a=parser.parse_args()
 out=Path(a.out);assert out.is_absolute()and out.parent==out.parent.resolve(strict=True)and not out.exists(),'NEW canonical output directory required';out.mkdir()
 try:
  assert sys.platform=='linux'and platform.machine()=='x86_64','SKIP3: this original runtime profile requires Linux x86_64'
  home=canonical(a.runtime_home);locale=canonical(a.locale_home);bwa=canonical(a.bwa)
  assert home.is_dir()and locale.is_dir()and bwa.is_file()
  for source in [home,locale,bwa]:assert source!=out and source not in out.parents and out not in source.parents,'Binding output must be disjoint from runtime'
  profile=Path(__file__).resolve().parent/'LOCK.json';lock=json.loads(profile.read_bytes());profilePin=pin(profile)
  assert lock['kind']=='ORIGINAL_JUICER16_CPU11902_RUNTIME_PROFILE'
  expand=lambda s:s.replace('@RUNTIME@',str(home)).replace('@BWA@',str(bwa))
  files,links,directories=population(home)
  assert files==lock['runtime_files'],'SKIP3: original runtime file identities/modes/population differ from qualified profile'
  assert links=={n:expand(v)for n,v in lock['runtime_links'].items()},'SKIP3: original runtime links differ'
  assert directories==sorted(lock['runtime_directories']),'SKIP3: original runtime directory population differs'
  localFiles,localLinks,localDirs=population(locale)
  assert not localLinks and {n:{k:v[k]for k in ['bytes','sha256']}for n,v in localFiles.items()}==lock['locale_files'],'SKIP3: exact private en_US.UTF-8 locale required'
  for n,v in lock['qualified_host_files'].items():
   p=canonical(expand(n));assert dict(**pin(p),mode=p.stat().st_mode&0o777)==v,'SKIP3: qualified critical host file differs: '+str(p)
  for alias,target in lock['qualified_host_aliases'].items():assert Path(expand(alias)).resolve(strict=True)==Path(expand(target)),'SKIP3: host alias differs: '+alias
  assert pin(bwa)==lock['classic_bwa'],'SKIP3: exact classic BWA0.7.17-r1188 binary required'
  assert not any((Path(p)/'nvcc').exists()for p in [str(home/'bin'),'/usr/bin','/bin']),'SKIP3: this CPU-only profile requires a separate environment without nvcc in the original source PATH'
  environment=dict(PATH=str(home/'bin')+':/usr/bin:/bin',JAVA_HOME=str(home/'java8/jdk8u514-b01'),LOCPATH=str(locale),LC_ALL='C',LANG='C',TZ='UTC',PYTHONDONTWRITEBYTECODE='1')
  probes=[]
  for name,argv,exitCode,marker in [('java8',[str(home/'bin/java'),'-version'],0,b'1.8.0_514'),('bwa',[str(home/'bin/bwa')],1,b'0.7.17-r1188'),('juicer-tools',['/usr/bin/bash',str(home/'application/scripts/juicer_tools'),'-V'],0,b'Juicer Tools Version 1.19.02')]:
   with(out/(name+'.stdout')).open('xb')as o,(out/(name+'.stderr')).open('xb')as e:code=subprocess.run(argv,cwd=out,env=environment,stdin=subprocess.DEVNULL,stdout=o,stderr=e,timeout=60).returncode
   assert code==exitCode and marker in (out/(name+'.stdout')).read_bytes()+(out/(name+'.stderr')).read_bytes(),'SKIP3: exact original version probe failed: '+name
   probes.append(dict(name=name,exit_code=code,stdout=pin(out/(name+'.stdout')),stderr=pin(out/(name+'.stderr'))))
  assert population(home)==(files,links,directories),'Runtime changed during binding'
  put(out/'runtime-binding.json',dict(schema_version=1,kind='BOUND_ORIGINAL_JUICER16_CPU11902',profile=profilePin,binder=pin(Path(__file__).resolve()),runtime_home=str(home),locale_home=str(locale),bwa=str(bwa),host_architecture='x86_64',probes=probes,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),installation_performed=False,old_reports_refreshed=False))
  put(out/'COMPLETED.json',dict(status='PASS_JUICER_RUNTIME_BINDING_ONLY',binding=pin(out/'runtime-binding.json'),analysis_executed=False))
  print('PASS_JUICER_RUNTIME_BINDING_ONLY: '+str(out/'runtime-binding.json'))
 except BaseException as failure:
  action='SKIP DEPENDENT ANALYSIS. Read SETUP.md and prepare the exact permitted runtime in a NEW isolated prefix, or qualify a new profile with complete original controls. Retain this failed binding and all original runtimes/reports. Never refresh saved hashes to pass. No source patch or input subset.'
  put(out/'FAILURE.json',dict(status='SKIP3_NO_QUALIFIED_JUICER_RUNTIME',cause=repr(failure),required_action=action));(out/'WARNINGS.md').write_text('# SKIP3: DEPENDENT ANALYSIS SKIPPED\n\n'+str(failure)+'\n\nREQUIRED ACTION: '+action+'\n');(out/'failure-stack.txt').write_text(traceback.format_exc());print('SKIP3: '+str(failure)+'\nREQUIRED ACTION: '+action,file=sys.stderr);return 3
 return 0
if __name__=='__main__':sys.exit(main())
