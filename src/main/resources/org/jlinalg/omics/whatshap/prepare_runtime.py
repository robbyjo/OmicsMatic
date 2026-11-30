#!/usr/bin/env python3
"""Separate, explicit, private setup of exact original WhatsHap prerequisites.

This program installs no system package and performs no user analysis. Complete
original wheels and Git release source remain unmodified and independently pinned.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import shutil
import signal
import stat
import subprocess
import sys
import tarfile
import urllib.request
import urllib.error
import zipfile

HERE=Path(__file__).resolve().parent
PROFILE='WHATSHAP_ORIGINAL_LINUX_PY311_V1'
ACTION='SKIP3/exit3 skips dependent analysis when exact prerequisites are missing, forbidden or unqualified. Supply the pinned offline archives or explicitly allow separate setup downloads on a permitted Linux x86_64 CPython3.11.11 host. Keep local WSL disabled. FAIL2/exit2 admits no completed setup or analysis: inspect INSTALL-PLAN.json, FAILURE.json and every command log; preserve original inputs and retry in a NEW path after diagnosis. Never patch packages, subset external inputs, repair identifiers or refresh old expected identities. Setup itself grants no analysis, tool-family or paper-reproduction qualification.'

class Unavailable(Exception):pass

def require(condition,message):
    if not condition:raise ValueError(message)

def pin(path):
    value=hashlib.sha256();size=0
    with path.open('rb')as stream:
        for data in iter(lambda:stream.read(1048576),b''):value.update(data);size+=len(data)
    return dict(bytes=size,sha256=value.hexdigest())

def write(path,value):path.write_bytes((json.dumps(value,indent=2,sort_keys=True)+'\n').encode())

def member(value):
    path=PurePosixPath(value)
    require(value and not path.is_absolute()and'\\'not in value and all(p not in['','..','.']for p in value.split('/'))and not any(ord(c)<32 or ord(c)==127 for c in value),'Unsafe original archive member')
    return path

def inventory(root):
    rows={}
    for path in sorted(root.rglob('*')):
        name=path.relative_to(root).as_posix();mode=path.lstat().st_mode
        if stat.S_ISLNK(mode):rows[name]=dict(kind='symlink',target=os.readlink(path),mode=stat.S_IMODE(mode))
        elif stat.S_ISREG(mode):rows[name]=dict(kind='file',pin=pin(path),mode=stat.S_IMODE(mode))
        elif stat.S_ISDIR(mode):rows[name]=dict(kind='directory',mode=stat.S_IMODE(mode))
        else:raise ValueError('Nonregular private runtime entry: '+name)
    return rows

def fetch(spec,archives,offline,allow):
    name=member(spec['filename']).as_posix();require('/'not in name,'Require a literal archive basename');target=archives/name
    if offline is not None:
        source=offline/name
        if not source.is_file()or source.is_symlink():raise Unavailable('Missing exact offline prerequisite: '+str(source))
        require(pin(source)=={k:spec[k]for k in['bytes','sha256']},'Offline original archive identity differs: '+name)
        shutil.copyfile(source,target)
    elif allow:
        require(spec['url'].startswith('https://'),'Original download requires HTTPS')
        with urllib.request.urlopen(spec['url'],timeout=45)as stream,target.open('xb')as output:
            size=0
            while True:
                data=stream.read(1048576)
                if not data:break
                size+=len(data);require(size<=spec['bytes'],'Original archive exceeds exact pinned length');output.write(data)
    else:raise Unavailable('No permitted download or offline prerequisite supplied: '+name)
    require(pin(target)=={k:spec[k]for k in['bytes','sha256']},'Complete original archive identity differs: '+name)
    return target

def extract_source(archive,root,spec):
    expected=spec['payload'];observed={};directories=[]
    with tarfile.open(archive,'r:gz')as tar:
        names=set();prefix=None
        for entry in tar:
            path=member(entry.name.rstrip('/'));parts=path.parts
            if prefix is None:prefix=parts[0]
            require(parts[0]==prefix,'Multiple source archive roots')
            if len(parts)==1:
                require(entry.isdir(),'Invalid original source root');continue
            name='/'.join(parts[1:]);require(name not in names,'Repeated original source entry');names.add(name);target=root.joinpath(*parts[1:])
            require(entry.mode&~0o777==0,'Unexpected privileged original source mode')
            if entry.isdir():
                target.mkdir(parents=True,exist_ok=True);directories.append((target,entry.mode));continue
            require(entry.isfile()and name in expected,'Unknown/nonregular original source payload: '+name)
            require(entry.size==expected[name]['bytes']and entry.mode==expected[name]['mode'],'Original source member size/mode differs')
            target.parent.mkdir(parents=True,exist_ok=True)
            with tar.extractfile(entry)as stream,target.open('xb')as output:shutil.copyfileobj(stream,output,1048576)
            os.chmod(target,entry.mode);require(pin(target)=={k:expected[name][k]for k in['bytes','sha256']},'Original source member differs');observed[name]=expected[name]
    require(set(observed)==set(expected)and len(observed)==spec['files'],'Incomplete original source population')
    for directory,mode in directories:os.chmod(directory,mode)

def verify_wheels(wheels,site):
    witnesses={};count=0
    for name,path in wheels.items():
        members=set()
        with zipfile.ZipFile(path)as archive:
            for entry in archive.infolist():
                if entry.is_dir():continue
                relative=member(entry.filename).as_posix();require(relative not in members,'Repeated original wheel member');members.add(relative)
                # Only a top-level distribution RECORD is rewritten by pip.
                # Vendored RECORD files remain original wheel payloads.
                if relative.count('/')==1 and relative.endswith('.dist-info/RECORD'):continue
                require('.data/'not in relative,'Unqualified wheel installation layout; no partial package substitution')
                target=site/relative;require(target.is_file()and not target.is_symlink(),'Missing original installed wheel payload: '+relative)
                value=hashlib.sha256();size=0
                with archive.open(entry)as stream:
                    for block in iter(lambda:stream.read(1048576),b''):size+=len(block);value.update(block)
                expected=dict(bytes=size,sha256=value.hexdigest());require(pin(target)==expected,'Installed wheel source differs: '+relative)
                require(relative not in witnesses,'Overlapping original wheel payloads');witnesses[relative]=expected;count+=1
    return witnesses,count

class Commands:
    def __init__(self,root,environment):self.root,self.environment,self.number=root,environment,0
    def run(self,argv):
        self.number+=1;stem=self.root/('command-%03d'%self.number);command=[str(x)for x in argv]
        with stem.with_suffix('.stdout').open('xb')as out,stem.with_suffix('.stderr').open('xb')as err:
            child=subprocess.Popen(command,cwd=self.root,env=self.environment,stdout=out,stderr=err,start_new_session=True)
            try:code=child.wait(timeout=600)
            except BaseException:
                try:os.killpg(child.pid,signal.SIGTERM)
                except ProcessLookupError:pass
                try:child.wait(timeout=10)
                except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL);child.wait(timeout=10)
                raise
        write(stem.with_suffix('.json'),dict(argv=command,exit_code=code));require(code==0,'Original setup command failed; inspect '+str(stem));return stem.with_suffix('.stdout')

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--edition',required=True);parser.add_argument('--out',type=Path,required=True);sources=parser.add_mutually_exclusive_group();sources.add_argument('--offline-archives',type=Path);sources.add_argument('--allow-download',action='store_true');args=parser.parse_args();root=None
    try:
        profiles=json.loads((HERE/'PROFILES.json').read_bytes());require(profiles['profile']==PROFILE,'Packaged original profile differs')
        if args.edition not in profiles['editions']:raise Unavailable('Only explicit original WhatsHap2.3/2.4 releases are prepared by this profile; no substitution')
        if platform.system()!='Linux'or platform.machine()not in['x86_64','AMD64']or platform.python_implementation()!='CPython'or platform.python_version()!=profiles['python_version']:
            raise Unavailable('Require permitted Linux x86_64 CPython'+profiles['python_version']+'; no host/version substitution or local WSL setup')
        os.umask(0o022)  # Reproducible private-tree payload modes; root stays 0700.
        supplied=args.out.absolute();require(not supplied.exists()and supplied.parent.resolve()==supplied.parent,'Require a NEW canonical private output path')
        supplied.mkdir(mode=0o700);root=supplied.resolve();require(stat.S_IMODE(root.stat().st_mode)==0o700,'Private setup root must be0700')
        edition=profiles['editions'][args.edition];selection=profiles['common_wheels']+[edition['wheel']];offline=None if args.offline_archives is None else args.offline_archives.resolve()
        write(root/'INSTALL-PLAN.json',dict(profile=PROFILE,edition=args.edition,python_version=profiles['python_version'],selected_wheels=selection,full_source=edition['full_source'],download_explicitly_allowed=args.allow_download,offline_archives=None if offline is None else str(offline),analysis_performed=False,required_action=ACTION))
        (root/'WARNINGS.md').write_text('# WhatsHap prerequisite setup\n\n'+ACTION+'\n\nThis is a separately selected reproducible runtime, not an identified author environment. Both original editions and scientific analysis need independent qualification.\n',encoding='utf8')
        archives=root/'archives';archives.mkdir();source=root/'source';source.mkdir();home=root/'home';home.mkdir();temp=root/'tmp';temp.mkdir()
        wheels={name:fetch(profiles['wheels'][name],archives,offline,args.allow_download)for name in selection}
        original=fetch(edition['full_source'],archives,offline,args.allow_download);extract_source(original,source,edition['full_source'])
        host=Path(sys.executable).resolve();environment=dict(PATH=str(host.parent)+':/usr/bin:/bin',HOME=str(home),TMPDIR=str(temp),LANG='C.UTF-8',LC_ALL='C.UTF-8',TZ='UTC',PYTHONNOUSERSITE='1',PYTHONDONTWRITEBYTECODE='1',PIP_CONFIG_FILE=os.devnull,PIP_NO_INDEX='1',PIP_DISABLE_PIP_VERSION_CHECK='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
        commands=Commands(root,environment);venv=root/'venv';commands.run([host,'-I','-B','-m','venv','--without-pip',venv]);python=venv/'bin/python'
        commands.run([host,'-I','-B','-m','pip','--python',python,'install','--no-input','--no-index','--no-deps','--no-compile','--disable-pip-version-check']+list(wheels.values()))
        commands.run([host,'-I','-B','-m','pip','--python',python,'check'])
        site=venv/'lib/python3.11/site-packages';witnesses,count=verify_wheels(wheels,site)
        probe=commands.run([python,'-I','-B','-c','import importlib.metadata,json,sys; import whatshap.core,pysam,numpy,scipy,networkx,Bio,pyfaidx,xopen,pulp; print(json.dumps({"prefix":sys.prefix,"packages":{n:importlib.metadata.version(n) for n in '+repr([k.split('-2.')[0]if k.startswith('whatshap-')else k for k in selection])+'}}))'])
        observed=json.loads(probe.read_bytes());require(Path(observed['prefix'])==venv,'Original Python prefix mismatch')
        for name in selection:
            distribution='whatshap'if name.startswith('whatshap-')else name;require(observed['packages'][distribution]==profiles['wheels'][name]['version'],'Installed original package version mismatch')
        banner=commands.run([python,'-I','-B','-m','whatshap','--version']).read_text().strip();require(banner==args.edition,'Original WhatsHap version banner differs: '+banner)
        verify_wheels(wheels,site);trees=dict(venv=inventory(venv),source=inventory(source));write(root/'INSTALLED-INVENTORY.json',trees);write(root/'WHEEL-PAYLOADS.json',witnesses)
        executables={str(host):pin(host)}
        for name in ['setsid','prlimit']:
            program=shutil.which(name,path='/usr/bin:/bin')
            if program is None:raise Unavailable('Required owned-process prerequisite missing: '+name)
            executables[str(Path(program).resolve())]=pin(Path(program).resolve())
        binding=dict(schema_version=1,profile=PROFILE,edition=args.edition,python_version=profiles['python_version'],root=str(root),python=str(python),host_python=str(host),site_packages=str(site),source=str(source),profiles_pin=pin(HERE/'PROFILES.json'),installer_pin=pin(HERE/'prepare_runtime.py'),inventory_pin=pin(root/'INSTALLED-INVENTORY.json'),wheel_payloads_pin=pin(root/'WHEEL-PAYLOADS.json'),archives={name:dict(path=str(path),pin=pin(path))for name,path in wheels.items()},full_source_archive=dict(path=str(original),pin=pin(original)),host_executables=executables,analysis_performed=False)
        write(root/'runtime-binding.json',binding);write(root/'COMPLETED.json',dict(status='ORIGINAL_WHATSHAP_PREREQUISITES_READY',binding_pin=pin(root/'runtime-binding.json'),whole_original_wheel_payload_files=count,whole_original_source_files=edition['full_source']['files'],setup_commands=commands.number,analysis_performed=False,catalog_credit=0,required_action=ACTION));print('PASS_ORIGINAL_WHATSHAP_PREREQUISITES_ONLY',args.edition,count);return 0
    except Exception as error:
        skipped=isinstance(error,(Unavailable,FileNotFoundError,PermissionError,urllib.error.URLError,TimeoutError));code=3 if skipped else 2
        if root is not None:
            write(root/'FAILURE.json',dict(status='SKIP3'if skipped else'FAIL2',cause=str(error),required_action=ACTION,analysis_performed=False));(root/'WARNINGS.md').write_text('# '+('SKIP3: dependent analysis skipped'if skipped else'FAIL2: no completed setup')+'\n\n'+str(error)+'\n\n'+ACTION+'\n',encoding='utf8')
        print(('SKIP3 - DEPENDENT ANALYSIS SKIPPED: 'if skipped else'FAIL2 - NO COMPLETED SETUP: ')+str(error)+'\n'+ACTION,file=sys.stderr);return code

if __name__=='__main__':raise SystemExit(main())
