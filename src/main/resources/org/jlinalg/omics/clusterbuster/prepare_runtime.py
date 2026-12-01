"""Separate private, unmodified Cluster-Buster source preparation; never called by analysis."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import subprocess
import sys
import urllib.error
import urllib.request


class Unavailable(Exception):
    pass


def pin(path):
    with path.open('rb') as stream:
        return dict(bytes=path.stat().st_size,sha256=hashlib.file_digest(stream,'sha256').hexdigest())


def save(path,value):
    with path.open('x',encoding='utf8',newline='\n') as stream:
        stream.write(json.dumps(value,indent=2)+'\n')


def source_files(root,lock):
    expected=lock['files']
    actual={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p.suffix in {'.cpp','.hpp'}}
    assert actual=={name for name in expected if Path(name).suffix in {'.cpp','.hpp'}},'Complete source translation-unit/header population differs'
    for name,wanted in expected.items():
        rel=PurePosixPath(name)
        assert not rel.is_absolute() and '..' not in rel.parts and '\\' not in name and ':' not in name
        path=root/name
        assert path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(root)
        assert pin(path)=={k:wanted[k] for k in ['bytes','sha256']},'Changed original source: '+name
    return {name:{k:row[k] for k in ['bytes','sha256']} for name,row in expected.items()}


def fetch(out,lock):
    for name,wanted in lock['files'].items():
        rel=PurePosixPath(name)
        assert not rel.is_absolute() and '..' not in rel.parts and ':' not in name and '\\' not in name
        url='https://raw.githubusercontent.com/weng-lab/cluster-buster/'+lock['commit']+'/'+name
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'OmicsMatic-ClusterBuster-preparation'}),timeout=45) as response:
                raw=response.read(wanted['bytes']+1)
        except (OSError,urllib.error.URLError) as error:
            raise Unavailable('Original source download unavailable or forbidden; supply exact permitted source separately: '+str(error)) from error
        assert len(raw)==wanted['bytes'] and hashlib.sha256(raw).hexdigest()==wanted['sha256'],'Original source integrity differs: '+name
        assert hashlib.sha1(('blob '+str(len(raw))+'\0').encode()+raw).hexdigest()==wanted['git_blob_sha1']
        path=out/name;path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('xb') as stream:stream.write(raw)
    source_files(out,lock)
    save(out/'FETCHED.json',dict(status='EXACT_ORIGINAL_CLUSTERBUSTER_SOURCE_FETCHED',commit=lock['commit'],
        files=len(lock['files']),compilation_performed=False,analysis_executed=False))


def build(source,compiler,out,lock):
    if not source.is_dir() or not compiler.is_file():
        raise Unavailable('A permitted exact source directory and existing g++ compiler are required. Separately fetch the source and install an allowed C++ toolchain; skip dependent analysis if installation is forbidden.')
    before=source_files(source,lock)
    try:
        version=subprocess.run([str(compiler),'--version'],capture_output=True,text=True,timeout=30)
    except OSError as error:
        raise Unavailable('Declared compiler could not start; install a permitted compiler separately: '+str(error)) from error
    assert version.returncode==0 and ('GCC' in version.stdout or 'g++' in version.stdout),'Expected a declared GNU C++ compiler'
    if sys.platform not in ['win32','linux']:
        raise Unavailable('This explicit source build profile supports native Windows or Linux; use an authorized supported host. Never enable local WSL.')
    windows=sys.platform=='win32'
    binary=out/('cbust.exe' if windows else 'cbust')
    flags=['-Wall','-std=c++0x','-O3','-march=x86-64','-DNDEBUG','-static']
    if windows:flags+=['-Wl,--no-insert-timestamp']
    flags+=['-DGIT_COMMIT_INFO="'+lock['version_macro']+'"']
    names=sorted(name for name in lock['files'] if name.endswith('.cpp'))
    command=[str(compiler)]+flags+['-o',str(binary)]+names
    try:
        result=subprocess.run(command,cwd=source,capture_output=True,timeout=180)
    except OSError as error:
        raise Unavailable('Compiler execution is unavailable or forbidden; no runtime prepared: '+str(error)) from error
    (out/'compile-stdout.log').write_bytes(result.stdout);(out/'compile-stderr.log').write_bytes(result.stderr)
    assert result.returncode==0,'Original compilation failed; inspect compile-stderr.log; no runtime binding admitted'
    assert source_files(source,lock)==before,'Original source changed during compilation'
    probe=subprocess.run([str(binary),'-V'],capture_output=True,timeout=30)
    assert probe.returncode==0 and probe.stdout.decode('ascii').strip()=='CLUSTER-BUSTER:  '+lock['version_macro'],'Original source version probe differs'
    save(out/'BUILD.json',dict(schema_version=1,status='UNMODIFIED_PRIVATE_CLUSTERBUSTER_SOURCE_BUILD',
        profile='CLUSTER_BUSTER_06FEE8B_GNU_STATIC_X64_V1',source_commit=lock['commit'],source_files=before,
        source_lock=pin(Path(__file__).with_name('source-lock.json')),source_patched=False,
        system='Windows' if windows else 'Linux',compiler_version=version.stdout,compiler_executable=pin(compiler),
        compiler_command=command,compiler_flags=flags,binary=pin(binary),binary_name=binary.name,
        version_stdout=probe.stdout.decode('ascii'),version_stderr=probe.stderr.decode('ascii'),
        algorithm_modified=False,author_build_reproduced=False,analysis_executed=False,
        binary_redistribution_authorized_by_this_record=False,
        note='Private build using the official documented installation approach. No project-wide source license is inferred. Source and compiler may be removed after validation when no longer needed; retain the permitted executable and this build record for analysis.'))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--fetch-source',action='store_true');mode.add_argument('--build',action='store_true')
    parser.add_argument('--source',type=Path);parser.add_argument('--compiler',type=Path);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();out=args.out.resolve();created=False
    try:
        if out.exists():raise ValueError('Output exists; preserve it and use a NEW path')
        lock=json.loads(Path(__file__).with_name('source-lock.json').read_bytes())
        out.mkdir();created=True
        if args.fetch_source:fetch(out,lock)
        else:
            if not args.source or not args.compiler:raise Unavailable('Build requires --source and --compiler; neither is installed implicitly')
            build(args.source.resolve(),args.compiler.resolve(),out,lock)
        print(json.dumps(dict(status='PREPARATION_COMPLETE',analysis_executed=False,out=str(out))))
        return 0
    except Exception as error:
        code=3 if isinstance(error,(Unavailable,PermissionError)) else 2
        action='Read preparation diagnostics. SKIP3: separately supply exact permitted prerequisites and skip dependent analysis. FAIL2: diagnose integrity, source or compiler failure before retrying a NEW path. Nothing is repaired or installed during analysis.'
        if created:save(out/'FAILURE.json',dict(status='SKIP3' if code==3 else 'FAIL2',error=str(error),required_action=action))
        print(('SKIP3 ANALYSIS SKIPPED: ' if code==3 else 'FAIL2 NO RUNTIME ADMITTED: ')+str(error)+'\nREQUIRED ACTION: '+action,file=sys.stderr)
        return code


if __name__=='__main__':
    sys.exit(main())
