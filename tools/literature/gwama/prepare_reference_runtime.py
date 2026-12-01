"""Explicit isolated original-GWAMA reference setup; analysis never invokes this installer."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import stat
import subprocess
import sys
import tarfile
import urllib.error
import urllib.request
import zipfile

ORIGINAL = dict(url='https://tools.gi.ut.ee/tools/GWAMA_v2.2.2.zip', file='GWAMA_v2.2.2.zip', bytes=74428,
    sha256='f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a')
ZLIB = dict(url='https://zlib.net/fossils/zlib-1.3.1.tar.gz', file='zlib-1.3.1.tar.gz', bytes=1512791,
    sha256='9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23')
COMPILER = dict(url='https://github.com/skeeto/w64devkit/releases/download/v2.11.0/w64devkit-x64-2.11.0.7z.exe',
    file='w64devkit-x64-2.11.0.7z.exe', bytes=68801240,
    sha256='54c2bb9962e8a30c8270e34c5efc3d5fee579f53087fa7d435b95fbba2af7b2b')


def pin(path):
    with path.open('rb') as f:
        return dict(bytes=path.stat().st_size, sha256=hashlib.file_digest(f,'sha256').hexdigest())


def download(out, row):
    path=out/row['file']
    request=urllib.request.Request(row['url'],headers={'User-Agent':'OmicsMatic-explicit-GWAMA-reference-setup'})
    with urllib.request.urlopen(request,timeout=60) as response, path.open('xb') as dst:
        count=0
        while True:
            block=response.read(1024*1024)
            if not block:break
            count+=len(block)
            if count>row['bytes']:raise ValueError('Exact download byte capacity exceeded: '+row['file'])
            dst.write(block)
    if pin(path)!={k:row[k] for k in ['bytes','sha256']}:
        raise ValueError('Exact original download identity differs: '+row['file'])


def run(command,cwd,env,out,label):
    with (out/(label+'.stdout.log')).open('xb') as stdout, (out/(label+'.stderr.log')).open('xb') as stderr:
        subprocess.run([str(x) for x in command],cwd=cwd,env=env,stdout=stdout,stderr=stderr,timeout=600,check=True)


def setup(args):
    out=args.out.resolve();out.mkdir()
    if os.name=='nt' and not args.bootstrap_windows_compiler and args.compiler is None:
        raise FileNotFoundError('Supply a permitted native GNU C++ compiler or explicitly select --bootstrap-windows-compiler')
    rows=[ORIGINAL,ZLIB]+([COMPILER] if os.name=='nt' and args.bootstrap_windows_compiler else [])
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(lambda row:download(out,row),rows))
    if os.name=='nt' and args.bootstrap_windows_compiler:
        seven=Path(shutil.which('7z') or 'C:/Program Files/7-Zip/7z.exe')
        if not seven.is_file():raise FileNotFoundError('Permitted7-Zip prerequisite missing; no compiler installed')
        listing=subprocess.check_output([str(seven),'l','-slt',str(out/COMPILER['file'])],text=True,encoding='utf8')
        entries=listing.split('----------',1)[1].strip().split('\n\n');total=0;names=set()
        for block in entries:
            fields=dict(line.split(' = ',1) for line in block.splitlines() if ' = ' in line)
            name=fields['Path'].replace('\\','/');p=PurePosixPath(name)
            if p.is_absolute() or '..' in p.parts or ':' in name or p.parts[0]!='w64devkit' or name in names:
                raise ValueError('Unsafe or duplicate compiler archive path')
            if fields.get('Symbolic Link') or fields.get('Hard Link'):raise ValueError('Compiler archive links unsupported')
            names.add(name);total+=int(fields.get('Size','0'))
        if not 9000<len(names)<30000 or total>2_000_000_000:raise ValueError('Compiler archive population/capacity differs')
        run([seven,'x','-y','-o'+str(out/'compiler'),out/COMPILER['file']],out,None,out,'extract-compiler')
        compiler=out/'compiler/w64devkit/bin/g++.exe';cc=compiler.parent/'gcc.exe';ar=compiler.parent/'ar.exe'
    else:
        selected=str(args.compiler) if args.compiler else shutil.which('g++')
        if not selected:raise FileNotFoundError('Permitted GNU C++ prerequisite missing')
        compiler=Path(selected).resolve()
        selected_cc=shutil.which('gcc');selected_ar=shutil.which('ar')
        if os.name=='nt':
            cc=compiler.parent/'gcc.exe';ar=compiler.parent/'ar.exe'
        else:
            if not selected_cc or not selected_ar:raise FileNotFoundError('Permitted GNU C compiler/archiver missing')
            cc=Path(selected_cc).resolve();ar=Path(selected_ar).resolve()
    for path in [compiler,cc,ar]:
        if not path.is_file():raise FileNotFoundError('Exact permitted compiler/archiver missing: '+str(path))
    env=dict(os.environ,PATH=str(compiler.parent)+os.pathsep+os.environ['PATH'])
    source=out/'source';source.mkdir()
    with zipfile.ZipFile(out/ORIGINAL['file']) as z:
        infos=z.infolist();seen=set();total=0
        for entry in infos:
            p=PurePosixPath(entry.filename)
            if p.is_absolute() or '..' in p.parts or ':' in entry.filename or '\\' in entry.filename or entry.filename in seen or stat.S_ISLNK(entry.external_attr>>16):
                raise ValueError('Unsafe original source archive entry')
            seen.add(entry.filename);total+=entry.file_size
            if len(p.parts)==1 and not entry.is_dir():
                (source/p.name).write_bytes(z.read(entry))
            elif p.parts[0]!='__MACOSX':raise ValueError('Unexpected non-source archive branch')
        if len(infos)>100 or total>1_000_000:raise ValueError('Original source archive capacity exceeded')
    source_pins={p.name:pin(p) for p in source.iterdir()}
    if len(source_pins)!=33:raise ValueError('Complete33-file original source required')
    zroot=out/'zlib';zroot.mkdir()
    with tarfile.open(out/ZLIB['file'],'r:gz') as t:
        members=t.getmembers();seen=set();total=0
        for m in members:
            p=PurePosixPath(m.name)
            if p.is_absolute() or '..' in p.parts or p.parts[0]!='zlib-1.3.1' or m.name in seen or not(m.isdir() or m.isfile()):
                raise ValueError('Unsafe or duplicate zlib archive entry')
            seen.add(m.name);total+=m.size
            if m.isfile():
                target=zroot/Path(*p.parts[1:]);target.parent.mkdir(parents=True,exist_ok=True)
                with target.open('xb') as f:f.write(t.extractfile(m).read())
        if len(seen)>1000 or total>30_000_000:raise ValueError('zlib archive capacity exceeded')
    z_pins={p.relative_to(zroot).as_posix():pin(p) for p in zroot.rglob('*') if p.is_file()}
    zfiles=['adler32','compress','crc32','deflate','gzclose','gzlib','gzread','gzwrite','infback','inffast','inflate','inftrees','trees','uncompr','zutil']
    run([cc,'-O2','-c',*[n+'.c' for n in zfiles]],zroot,env,out,'build-zlib')
    run([ar,'rcs','libz.a',*[n+'.o' for n in zfiles]],zroot,env,out,'archive-zlib')
    runtime=out/'runtime';runtime.mkdir();binary=runtime/('GWAMA.exe' if os.name=='nt' else 'GWAMA')
    files=['main','marker','statistics','study','chisquaredistr','normaldistr','gammaf','igammaf','ap','global','problem','tools','cohort','commandLine','readFile']
    command=[compiler,*[source/(n+'.cpp') for n in files],'-Wno-deprecated','-O3','-march=x86-64','-static','-I'+str(zroot),zroot/'libz.a']
    if os.name=='nt':command+=['-Wl,--no-insert-timestamp']
    command+=['-o',binary];run(command,source,env,out,'build-original')
    version=subprocess.run([str(binary),'--version'],capture_output=True,timeout=30,check=True)
    if version.stdout.strip()!=b'GWAMA version: 2.2.2':raise ValueError('Original executable version differs')
    if any(pin(source/n)!=wanted for n,wanted in source_pins.items()) or any(pin(zroot/n)!=wanted for n,wanted in z_pins.items()):
        raise ValueError('Original source changed during compilation')
    record=dict(status='BUILT_UNMODIFIED_OFFICIAL_GWAMA222_REFERENCE_RUNTIME',source_archive=pin(out/ORIGINAL['file']),source_url=ORIGINAL['url'],
        complete_source_files=source_pins,original_source_patched=False,compiler_executable=pin(compiler),
        compiler_version=subprocess.check_output([str(compiler),'--version'],env=env).decode(),
        zlib_bootstrap=ZLIB,zlib_source_files=z_pins,zlib_static_library=pin(zroot/'libz.a'),command=[str(x) for x in command],
        binary=pin(binary),literal_version_stdout=version.stdout.decode(),literal_analysis_log_label='2.1',literal_unused_makefile_version='2.7',
        native_host=True,local_wsl_created_or_enabled=False,global_environment_changed=False,analysis_executed=False,
        qualified=False,historical_gwama21_reproduced=False,whole_goal_complete=False)
    (runtime/'BUILD.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8',newline='\n')
    ready=dict(status='PERMITTED_ORIGINAL_GWAMA_REFERENCE_PREREQUISITE_READY',source=str(source),compiler=str(compiler),
        zlib=str(zroot),runtime=str(binary),build=str(runtime/'BUILD.json'),original_source_patched=False,whole_goal_complete=False)
    (out/'READY.json').write_text(json.dumps(ready,indent=2)+'\n',encoding='utf8',newline='\n')
    print(json.dumps(ready))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--compiler',type=Path);parser.add_argument('--bootstrap-windows-compiler',action='store_true')
    args=parser.parse_args()
    try:setup(args)
    except Exception as error:
        code=3 if isinstance(error,(PermissionError,FileNotFoundError,urllib.error.URLError)) else 2
        print(('SKIP3 ANALYSIS SKIPPED: ' if code==3 else 'FAIL2 NO RUNTIME ADMITTED: ')+str(error),file=sys.stderr)
        print('REQUIRED ACTION: Supply permitted exact source/compiler/7-Zip prerequisites separately when missing or forbidden. Diagnose integrity, build or process errors and retry NEW paths. No dependent analysis started; local WSL remains disabled.',file=sys.stderr)
        sys.exit(code)
