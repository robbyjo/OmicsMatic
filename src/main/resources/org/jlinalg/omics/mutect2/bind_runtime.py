#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Bind an existing original GATK JAR, complete JDK payload and linked host files.

This helper performs no installation and no scientific analysis. Each report is new.
It records existing JDK links, including optional dangling links, without repairing them.
"""
from pathlib import Path
import argparse,hashlib,json,os,platform,re,signal,stat,subprocess,sys,traceback
def identity(p):
 s=p.stat()
 with p.open('rb')as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
 t=p.stat()
 if(s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)!=(t.st_dev,t.st_ino,t.st_size,t.st_mtime_ns):raise ValueError('File changed while binding: '+str(p))
 return dict(bytes=s.st_size,sha256=digest)
def state(p):
 s=p.lstat()
 if stat.S_ISLNK(s.st_mode):return dict(kind='symlink',target=os.readlink(p),resolved=str(p.resolve()),exists=p.exists())
 if stat.S_ISDIR(s.st_mode):return dict(kind='directory',mode=stat.S_IMODE(s.st_mode))
 if stat.S_ISREG(s.st_mode):return dict(kind='file',mode=stat.S_IMODE(s.st_mode),**identity(p))
 raise ValueError('Unsupported complete runtime member: '+str(p))
def tree(root):
 result={}
 for parent,dirs,names in os.walk(root,followlinks=False):
  for name in dirs+names:
   p=Path(parent)/name;result[p.relative_to(root).as_posix()]=state(p)
   if len(result)>100000:raise ValueError('Complete JDK inventory exceeds capacity')
 return result
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--gatk',required=True,type=Path);parser.add_argument('--java-home',required=True,type=Path);parser.add_argument('--out',required=True,type=Path);a=parser.parse_args();out=a.out.absolute()
 if out.parent.resolve()!=out.parent or out.exists():raise ValueError('Require new canonical binding report with existing parent')
 out.mkdir();action='SKIP3: missing or forbidden exact prerequisites skip dependent analysis. Supply the pinned original GATK4.7 JAR and a permitted working Java17+ runtime, then create a NEW binding. Where installation is allowed, use the repository tools/literature/install_gatk.py --allow-download, or supply the exact offline archive. Analysis performs no installation. FAIL2: preserve this report and all original files, diagnose integrity/platform/process/capacity failures; do not refresh old reports or expected identities.'
 def put(name,value):
  with(out/name).open('x',encoding='utf8',newline='\n')as f:json.dump(value,f,indent=2);f.write('\n')
 try:
  if platform.system()!='Linux' or platform.machine()not in ['x86_64','amd64']:raise PermissionError('Use permitted Linux x86_64 Python/Java, including WSL')
  assets=Path(__file__).resolve().parent;profile=json.loads((assets/'PROFILE.json').read_bytes());jar=a.gatk.resolve(strict=True);jdk=a.java_home.resolve(strict=True);java=jdk/'bin/java'
  if not jar.is_file()or identity(jar)!=profile['jar']:raise ValueError('Original complete GATK4.7 JAR identity differs')
  if not java.is_file()or not os.access(java,os.X_OK):raise PermissionError('Required Java execution missing or forbidden')
  for p in [jar,jdk]:
   if p==out or out in p.parents or p in out.parents:raise ValueError('Binding report and runtime inputs must be disjoint')
  payload=tree(jdk);external={}
  for relative,row in payload.items():
   if row['kind']=='symlink'and row['exists']:
    target=Path(row['resolved'])
    if not target.is_relative_to(jdk)and str(target)not in external:
     external[str(target)]=dict(root=state(target),files=tree(target)if target.is_dir()else None)
  host={}
  for name in ['bin/java','lib/server/libjvm.so','lib/libjava.so','lib/libnio.so','lib/libnet.so','lib/libzip.so','lib/libjimage.so']:
   p=jdk/name
   if not p.is_file():raise FileNotFoundError('Required JVM member absent: '+str(p))
   # libjava is normally loaded after libjvm by the Java launcher. Isolated
   # ldd lacks that already-loaded JVM namespace. Supply ONLY those original
   # contained JVM library directories for this dependency-listing diagnostic.
   diagnostic_env=dict(PATH='/usr/bin:/bin',LANG='C.UTF-8',LC_ALL='C.UTF-8',LD_LIBRARY_PATH=str(jdk/'lib/server')+':'+str(jdk/'lib'))
   run=subprocess.run(['/usr/bin/ldd',str(p)],env=diagnostic_env,stdin=subprocess.DEVNULL,capture_output=True,check=True,timeout=60)
   if b'not found'in run.stdout+run.stderr:raise FileNotFoundError('Required Java linked library absent: '+str(p))
   for value in re.findall(rb'(?:=>\s*)?(/[^\s()]+)',run.stdout):
    target=Path(os.fsdecode(value)).resolve(strict=True)
    if not target.is_relative_to(jdk):host[str(target)]=state(target)
  for name in ['/usr/bin/setsid','/usr/bin/prlimit','/usr/bin/bash']:
   p=Path(name).resolve(strict=True)
   if not os.access(p,os.X_OK):raise PermissionError('Required process helper unavailable: '+name)
   host[str(p)]=state(p)
  # Public loader configuration can change library resolution; never ignore it.
  for name in ['/etc/ld.so.cache','/etc/ld.so.preload']:
   p=Path(name)
   if p.exists():host[str(p.resolve(strict=True))]=state(p.resolve(strict=True))
  env=dict(PATH='/usr/bin:/bin',LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',HOME=str(out));probes=[]
  for label,argv in [('java',[str(java),'-version']),('gatk',[str(java),'-Xmx512m','-XX:ActiveProcessorCount=1','-jar',str(jar),'--version'])]:
   with(out/(label+'.stdout')).open('xb')as stdout,(out/(label+'.stderr')).open('xb')as stderr:
    child=subprocess.Popen(argv,cwd=out,env=env,stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr,start_new_session=True)
    try:code=child.wait(timeout=120)
    except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL);child.wait();raise
   if code:raise PermissionError('Exact runtime cannot load: '+label+'; inspect original stderr')
   probes.append(dict(label=label,argv=argv,exit_code=code,stdout=identity(out/(label+'.stdout')),stderr=identity(out/(label+'.stderr'))))
  gatk=(out/'gatk.stdout').read_text()+(out/'gatk.stderr').read_text();jtext=(out/'java.stdout').read_text()+(out/'java.stderr').read_text()
  if 'The Genome Analysis Toolkit (GATK) v4.7.0.0'not in gatk:raise ValueError('Literal original GATK version differs')
  version=re.search(r'version "([0-9]+)',jtext)
  if not version or int(version.group(1))<17:raise PermissionError('GATK4.7 requires a permitted compatible Java17+ runtime')
  if tree(jdk)!=payload or identity(jar)!=profile['jar']:raise ValueError('Complete original runtime changed during probes')
  for name,row in external.items():
   p=Path(name)
   if state(p)!=row['root']or(row['files']is not None and tree(p)!=row['files']):raise ValueError('External JDK payload changed during probes: '+name)
  for name,wanted in host.items():
   if state(Path(name))!=wanted:raise ValueError('Host file changed during probes: '+name)
  probe=dict(status='ORIGINAL_GATK_AND_JAVA_LOAD_ONLY',probes=probes,scientific_analysis_performed=False);put('probe.json',probe)
  result=dict(kind='BOUND_ORIGINAL_GATK_MUTECT2_RUNTIME',version='4.7.0.0',kernel=platform.release(),java_home=str(jdk),java=str(java),java_home_mode=stat.S_IMODE(jdk.stat().st_mode),java_files=payload,external_java_roots=external,host_files=host,runtime_jar=str(jar),jar_identity=identity(jar),profile=identity(assets/'PROFILE.json'),binder=identity(Path(__file__).resolve()),probe=identity(out/'probe.json'),installation_performed=False,old_reports_refreshed=False,whole_goal_complete=False);put('runtime-binding.json',result)
  (out/'WARNINGS.md').write_text(action+'\n\nThis is observed runtime integrity and load evidence, not scientific model qualification. Optional dangling JDK links are retained literally. Actual compression/backend messages must be read from each analysis.\n')
  put('COMPLETED.json',dict(status='BOUND_ORIGINAL4700_JAR_FULL_JDK_AND_LINKED_HOST_FILES_NO_ANALYSIS',binding=identity(out/'runtime-binding.json'),JDK_members=len(payload),external_JDK_roots=len(external),host_files=len(host),scientific_analysis_performed=False,installation_performed=False,whole_goal_complete=False));print('BOUND_ORIGINAL_MUTECT2_RUNTIME',len(payload),len(external),len(host),flush=True);return 0
 except Exception as e:
  code=3 if isinstance(e,(FileNotFoundError,PermissionError))else 2;put('FAILURE.json',dict(status='SKIP3'if code==3 else'FAIL2',cause=repr(e),required_action=action,scientific_analysis_performed=False));(out/'WARNINGS.md').write_text(action+'\n'+repr(e)+'\n');(out/'stack.txt').write_text(traceback.format_exc());print(('SKIP3'if code==3 else'FAIL2')+': '+str(e)+'. '+action,file=sys.stderr);return code
if __name__=='__main__':sys.exit(main())
