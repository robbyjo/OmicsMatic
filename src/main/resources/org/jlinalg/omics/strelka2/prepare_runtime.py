#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Separate original Strelka setup and complete private Python2 isolation. No scientific analysis.

The original Python source prefix is never executed or modified. A complete new
copy receives explicit standard-library cache initialization before binding.
"""
from pathlib import Path,PurePosixPath
import argparse,hashlib,json,os,platform,re,shutil,signal,stat,subprocess,sys,tarfile,traceback,urllib.request

ACTION=('SKIP3/exit3: missing, forbidden or unqualified exact prerequisites skip dependent analysis. '
        'Supply the complete pinned official Strelka2.9.10 archive and a permitted complete Python2.7.15 source prefix; '
        'run this separate setup into NEW private paths. Where download/install is forbidden, ask the administrator '
        'for the exact offline prerequisites and retain the skip. Analysis never installs software. '
        'FAIL2/exit2: preserve whole inputs, runtimes and all failed/partial setup or analysis output; diagnose before NEW paths. '
        'Never patch upstream, refresh old expected identities, subset external inputs, rename identifiers, '
        'repair nonfinite values or silently change scientific settings/capacity. Read WARNINGS.md, FAILURE.json and original logs.')
def identity(p):
 s=p.stat()
 with p.open('rb')as f:value=dict(bytes=s.st_size,sha256=hashlib.file_digest(f,'sha256').hexdigest())
 t=p.stat()
 if(s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)!=(t.st_dev,t.st_ino,t.st_size,t.st_mtime_ns):raise ValueError('File changed during complete setup: '+str(p))
 return value
def state(p):
 s=p.lstat();row=dict(mode=stat.S_IMODE(s.st_mode))
 if stat.S_ISLNK(s.st_mode):row.update(kind='symlink',target=os.readlink(p),resolved=str(p.resolve(strict=True)))
 elif stat.S_ISDIR(s.st_mode):row.update(kind='directory')
 elif stat.S_ISREG(s.st_mode):row.update(kind='file',**identity(p))
 else:raise ValueError('Unsupported complete runtime member: '+str(p))
 return row
def tree(root):
 result={}
 for parent,dirs,names in os.walk(root,followlinks=False):
  for name in dirs+names:
   p=Path(parent)/name;row=state(p)
   if row['kind']=='symlink'and not Path(row['resolved']).is_relative_to(root):raise ValueError('Runtime link escapes complete declared prefix: '+str(p))
   result[p.relative_to(root).as_posix()]=row
   if len(result)>100000:raise ValueError('Complete runtime entry capacity exceeded; no prefix admitted')
 return result
def independent(rows):return {n:{k:v for k,v in row.items()if k!='resolved'}for n,row in rows.items()}
def host_state(p):
 row=state(p)
 if row['kind']=='file':row['canonical']=str(p.resolve(strict=True))
 return row
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--python-source-root',required=True,type=Path);parser.add_argument('--runtime-parent',required=True,type=Path);parser.add_argument('--out',required=True,type=Path);parser.add_argument('--offline-archive',type=Path);parser.add_argument('--allow-download',action='store_true');a=parser.parse_args();out=a.out.absolute()
 if out.parent.resolve()!=out.parent or out.exists():raise ValueError('Require NEW canonical setup report with existing parent')
 out.mkdir()
 def put(n,v):
  with(out/n).open('x',encoding='utf8',newline='\n')as f:json.dump(v,f,indent=2);f.write('\n')
 try:
  if platform.system()!='Linux'or platform.machine()not in ['x86_64','amd64']:raise PermissionError('Original selected profile requires permitted Linux x86_64 setup')
  assets=Path(__file__).resolve().parent;profile=json.loads((assets/'PROFILE.json').read_bytes());source=a.python_source_root.resolve(strict=True);parent=a.runtime_parent.absolute()
  if not source.is_dir()or not(source/'bin/python2.7').is_file():raise FileNotFoundError('Complete permitted Python2.7.15 source prefix unavailable')
  if parent.exists()or parent.parent.resolve()!=parent.parent:raise ValueError('Require NEW canonical private runtime parent')
  for x,y in [(source,parent),(source,out),(parent,out)]:
   if x==y or x in y.parents or y in x.parents:raise ValueError('Runtime/source/setup paths must be disjoint')
  if not re.fullmatch(r'/[A-Za-z0-9_./-]+',str(parent)):raise PermissionError('Unqualified upstream shell-runtime path encoding; use a NEW explicitly safe runtime path')
  original=tree(source);put('python-source-before.json',original)
  if a.offline_archive is not None:archive=a.offline_archive.resolve(strict=True)
  else:
   if not a.allow_download:raise FileNotFoundError('Supply exact --offline-archive or explicitly permit --allow-download during separate setup')
   cache=out/'download-cache';cache.mkdir()
   for key in ['binary','source']:
    entry=profile[key];p=cache/entry['url'].rsplit('/',1)[-1]
    with urllib.request.urlopen(urllib.request.Request(entry['url'],headers={'User-Agent':'OmicsMatic-strelka2-setup'}),timeout=180)as response,p.open('xb')as f:
     while block:=response.read(1048576):f.write(block)
    if identity(p)!={k:entry[k]for k in['bytes','sha256']}:raise ValueError('Exact complete upstream download identity differs')
   archive=cache/profile['binary']['url'].rsplit('/',1)[-1]
  if identity(archive)!={k:profile['binary'][k]for k in['bytes','sha256']}:raise ValueError('Exact complete original Strelka binary archive differs')
  parent.mkdir();strelka=parent/profile['archive_root'];private=parent/'python2'
  with tarfile.open(archive)as t:
   for member in t.getmembers():
    parts=PurePosixPath(member.name);path=parent.joinpath(*parts.parts)
    if parts.is_absolute()or '..'in parts.parts or parts.parts[0]!=profile['archive_root']or not(member.isfile()or member.isdir()):raise ValueError('Unsafe/unqualified whole original archive entry')
    if member.isdir():path.mkdir(exist_ok=True);os.chmod(path,member.mode)
    else:
     with path.open('xb')as f:f.write(t.extractfile(member).read())
     os.chmod(path,member.mode)
  if tree(strelka)!=profile['payload']:raise ValueError('Whole original Strelka archive extraction differs')
  shutil.copytree(source,private,symlinks=True,copy_function=shutil.copy2)
  if independent(tree(private))!=independent(original):raise ValueError('Complete private Python copy differs from source')
  for n,row in original.items():
   if row['kind']=='file'and os.stat(source/n).st_ino==os.stat(private/n).st_ino:raise ValueError('Private Python must not remain hardlinked to an existing shared runtime')
  python=(private/'bin/python2.7').resolve(strict=True);env=dict(PATH=str(private/'bin')+':/usr/bin:/bin',HOME=str(out),TMPDIR=str(out),LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1')
  def probe(label,argv,environment):
   put(label+'-COMMAND.json',dict(argv=argv,env=environment))
   with(out/(label+'.stdout')).open('xb')as stdout,(out/(label+'.stderr')).open('xb')as stderr:
    p=subprocess.Popen(argv,env=environment,cwd=out,stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr,start_new_session=True)
    try:code=p.wait(timeout=120)
    except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait();raise
   if code:raise PermissionError('Selected original runtime cannot load: '+label+'; inspect original stdout/stderr')
   return dict(label=label,argv=argv,exit_code=code,stdout=identity(out/(label+'.stdout')),stderr=identity(out/(label+'.stderr')))
  # -E is deliberate: explicitly initialize Python's own cache in this NEW copy.
  # No original .py/.so/ELF file, old cache or saved binding is changed.
  probe('python-cache-setup',[str(python),'-E','-s','-c','import sys,json,_sysconfigdata; print(json.dumps(dict(version=sys.version,prefix=sys.prefix,paths=sys.path)))'],env)
  pyprobe=json.loads((out/'python-cache-setup.stdout').read_bytes())
  if not pyprobe['version'].startswith(profile['python_version']+' ')or pyprobe['prefix']!=str(private)or any(p.startswith(str(source))for p in pyprobe['paths']):raise PermissionError('Unqualified isolated Python version or prefix')
  pythonFiles=tree(private);changed=(set(original)^set(pythonFiles))|{n for n in set(original)&set(pythonFiles)if independent({n:original[n]})!=independent({n:pythonFiles[n]})}
  if not changed<={'lib/python2.7/_sysconfigdata.pyc'}:raise ValueError('Unexpected private Python setup mutation; preserve and diagnose: '+repr(changed))
  if tree(source)!=original:raise ValueError('Original shared Python changed during private setup')
  host={};elfs=[]
  for p in list((strelka/'libexec').iterdir())+[python]:
   if p.is_file():
    with p.open('rb')as f:magic=f.read(4)
    if magic==b'\x7fELF':elfs.append(p)
  helpers=['/usr/bin/python3','/usr/bin/bash','/usr/bin/setsid','/usr/bin/prlimit','/usr/bin/hostname','/usr/bin/env','/usr/bin/cat','/usr/bin/mkdir','/usr/bin/rm','/usr/bin/mv','/usr/bin/cp','/usr/bin/ln','/usr/bin/sleep','/usr/bin/date','/usr/bin/uname','/usr/bin/wc','/usr/bin/awk','/usr/bin/sed','/usr/bin/grep','/usr/bin/head','/usr/bin/sort']
  for name in helpers:
   requested=Path(name);p=requested.resolve(strict=True)
   if not os.access(p,os.X_OK):raise PermissionError('Required source process helper unavailable: '+name)
   host[str(requested)]=host_state(requested);host[str(p)]=host_state(p);elfs.append(p)
  ldd=[]
  for p in sorted(set(elfs)):
   result=subprocess.run(['/usr/bin/ldd',str(p)],env=dict(PATH='/usr/bin:/bin',LANG='C',LC_ALL='C'),capture_output=True,text=True,timeout=30);ldd.append(dict(file=str(p),exit_code=result.returncode,stdout=result.stdout,stderr=result.stderr));text=result.stdout+result.stderr
   if 'not found'in text:raise PermissionError('Required original selected ELF dependency unavailable: '+str(p))
   if result.returncode and not any(s in text for s in['not a dynamic executable','statically linked']):raise PermissionError('Cannot establish selected original ELF load closure: '+str(p))
   for name in re.findall(r'(?:=>\s*|^\s*)(/[^\s()]+)',text,re.M):
    requested=Path(name);q=requested.resolve(strict=True)
    if not q.is_relative_to(strelka)and not q.is_relative_to(private):host[str(requested)]=host_state(requested);host[str(q)]=host_state(q)
  for name in ['/etc/ld.so.cache','/etc/ld.so.preload']:
   p=Path(name)
   if p.exists():host[str(p.resolve(strict=True))]=host_state(p.resolve(strict=True))
  put('selected-elf-load-closure.json',ldd)
  probes=[probe('python',[str(python),'-E','-s','-B','--version'],env),probe('strelka',[str(python),'-E','-s','-B',str(strelka/'bin/configureStrelkaSomaticWorkflow.py'),'--version'],env)]
  if(out/'strelka.stdout').read_text().strip()!=profile['edition']:raise ValueError('Exact original Strelka version differs')
  if tree(strelka)!=profile['payload']or tree(private)!=pythonFiles or tree(source)!=original:raise ValueError('Complete original/private runtime changed during load probes')
  if any(host_state(Path(n))!=row for n,row in host.items()):raise ValueError('Selected host load closure changed during setup')
  evidence=dict(status='ORIGINAL_STRELKA_AND_ISOLATED_PYTHON_LOAD_ONLY',probes=probes,scientific_analysis_performed=False);put('probe.json',evidence)
  isolation=dict(status='COMPLETE_NEW_PRIVATE_PYTHON_COPY_STANDARD_CACHE_INITIALIZED_BEFORE_BINDING',source=str(source),source_manifest=identity(out/'python-source-before.json'),source_unchanged=True,no_hardlinks_to_source=True,derived_standard_cache_changes=sorted(changed),source_code_or_ELF_patches=False,scientific_analysis_performed=False);put('isolation.json',isolation)
  binding=dict(kind='BOUND_ORIGINAL_STRELKA2910_PRIVATE_PYTHON_RUNTIME',version='2.9.10',python_version=profile['python_version'],kernel=platform.release(),strelka_root=str(strelka),strelka_root_mode=stat.S_IMODE(strelka.stat().st_mode),strelka_files=profile['payload'],python_root=str(private),python_root_mode=stat.S_IMODE(private.stat().st_mode),python=str(python),python_files=pythonFiles,host_files=host,profile=identity(assets/'PROFILE.json'),preparer=identity(Path(__file__).resolve()),probe=identity(out/'probe.json'),isolation=identity(out/'isolation.json'),load_closure=identity(out/'selected-elf-load-closure.json'),analysis_performed=False,old_reports_refreshed=False,whole_goal_complete=False);put('runtime-binding.json',binding)
  (out/'WARNINGS.md').write_text(ACTION+'\n\nSetup binds selected executable/helper load closure and complete original/private payloads. It does not qualify an original somatic fit, authenticate execution history or certify every unused dependency. Python is fully copied with independent files; shared source remains unchanged.\n')
  put('COMPLETED.json',dict(status='PREPARED_ORIGINAL_STRELKA2910_FULL_PRIVATE_PYTHON_AND_LOAD_CLOSURE_NO_ANALYSIS',binding=identity(out/'runtime-binding.json'),original_Strelka_members=len(profile['payload']),private_Python_members=len(pythonFiles),host_files=len(host),scientific_analysis_performed=False,old_reports_refreshed=False,whole_goal_complete=False));print('PREPARED_ORIGINAL_STRELKA_PRIVATE_RUNTIME_NO_ANALYSIS',len(pythonFiles),len(host),flush=True);return 0
 except Exception as e:
  code=3 if isinstance(e,(FileNotFoundError,PermissionError))else 2;put('FAILURE.json',dict(status='SKIP3'if code==3 else'FAIL2',cause=repr(e),required_action=ACTION,scientific_analysis_performed=False));(out/'WARNINGS.md').write_text(ACTION+'\n'+repr(e)+'\n');(out/'failure.stacktrace').write_text(traceback.format_exc());print(('SKIP3'if code==3 else'FAIL2')+': '+str(e)+'. '+ACTION,file=sys.stderr);return code
if __name__=='__main__':sys.exit(main())
