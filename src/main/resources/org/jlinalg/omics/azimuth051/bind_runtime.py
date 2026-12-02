# SPDX-License-Identifier: GPL-3.0-or-later
"""Bind an explicitly prepared private original Azimuth runtime; no installation."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

COMMITS = dict(Azimuth='ad5929686e005ae91d8452187a3a1d8c0563fdd5',
    presto='b5df6ee6097eb62522f2e557aa93ac21bab2d05f',
    SeuratData='3e51f44303069b64f5dc4d68e6a3d4a343f55c39',
    SeuratDisk='877d4e18ab38c686f5db54f8cd290274ccdbe295')
PROFILE = 'original-Azimuth051-Seurat601-native-R462-GSL28-v1'


def require(value, message):
    if not value:
        raise ValueError(message)


def pin(path):
    with Path(path).open('rb') as stream:
        return dict(bytes=os.fstat(stream.fileno()).st_size,
                    sha256=hashlib.file_digest(stream, 'sha256').hexdigest())


def write(path, value):
    with Path(path).open('x', encoding='utf8', newline='\n') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + '\n')


def environment(root):
    return dict(PATH='/usr/bin:/bin', LANG='C', LC_ALL='C', TZ='UTC',
        HOME=str(Path.home()), R_LIBS_USER=str(root/'library'),
        LD_LIBRARY_PATH=str(root/'native/gsl-2.8/lib'),
        OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
        PYTHONDONTWRITEBYTECODE='1')


def verify(root, binding):
    require(binding['profile'] == PROFILE and binding['root'] == str(root), 'Exact explicitly selected runtime profile required')
    require(binding['commits'] == COMMITS, 'Original pinned source commits differ')
    for name, expected in binding['files'].items():
        path = Path(name)
        require(path.is_file() and str(path.resolve(strict=True)) == name and pin(path) == expected,
                'Bound original runtime changed/missing: ' + name)
    for name, target in binding['links'].items():
        require(Path(name).is_symlink() and os.readlink(name) == target, 'Bound runtime link changed: ' + name)
    current_files=set();current_links={}
    for base in binding['inventory_roots']:
        for directory, dirs, names in os.walk(base,followlinks=False):
            for name in list(dirs):
                path=Path(directory)/name
                if path.is_symlink():
                    current_links[str(path)]=os.readlink(path);dirs.remove(name)
            for name in names:
                path=Path(directory)/name
                if path.is_symlink():current_links[str(path)]=os.readlink(path)
                if path.is_file():current_files.add(str(path.resolve(strict=True)))
    require(current_files==set(binding['root_files']) and current_links==binding['root_links'],
            'Original provider inventory gained/lost files or links; do not refresh an active binding')
    code='.libPaths(c('+json.dumps(str(root/'library'))+',.libPaths()));cat(jsonlite::toJSON(.libPaths()))'
    result=subprocess.run([binding['rscript'],'--vanilla','-e',code],env=environment(root),capture_output=True,text=True,timeout=60)
    require(result.returncode==0 and json.loads(result.stdout)==binding['probe']['libraries'],
            'Effective original R library search paths changed')


def bind(root, rscript, out):
    require(sys.platform == 'linux' and os.uname().machine == 'x86_64', 'Existing allowed native Linux x86_64 host required; no WSL setup')
    root = root.resolve(strict=True); rscript = rscript.resolve(strict=True)
    require((root/'metadata/ORIGINAL-RUNTIME-LOAD.json').is_file(), 'Complete original namespace setup marker required')
    sources = json.loads((root/'metadata/GITHUB-SOURCE-LOCKS.json').read_bytes())
    for name, commit in COMMITS.items():
        require(sources[name]['commit'] == commit and pin(root/'source-cache'/(name+'.tar.gz')) ==
                {k:sources[name][k] for k in ['bytes','sha256']}, 'Pinned original GitHub source differs: ' + name)
    # Probe all effective library roots, not only packages eagerly loaded by library().
    # This includes packages loaded lazily during mapping; no runtime bytes leave this host.
    code = '.libPaths(c(' + json.dumps(str(root/'library')) + ',.libPaths()));'
    code += 'suppressPackageStartupMessages(library(Azimuth));suppressPackageStartupMessages(library(Seurat));'
    code += 'stopifnot(as.character(getRversion())=="4.6.2",as.character(packageVersion("Azimuth"))=="0.5.1",'
    code += 'as.character(packageVersion("Seurat"))=="6.0.1",as.character(packageVersion("SeuratObject"))=="5.4.0");'
    code += 'cat(jsonlite::toJSON(list(R=as.character(getRversion()),R_home=R.home(),R_components=list(etc=R.home("etc"),share=R.home("share"),include=R.home("include"),doc=R.home("doc")),libraries=.libPaths(),'
    code += 'packages=lapply(loadedNamespaces(),function(p)list(name=p,version=as.character(packageVersion(p)),path=find.package(p)))),'
    code += 'auto_unbox=TRUE,digits=NA))'
    result = subprocess.run([str(rscript),'--vanilla','-e',code], env=environment(root), capture_output=True, text=True, timeout=180)
    require(result.returncode == 0, 'Original runtime namespace probe failed: ' + result.stderr[-4000:])
    probe = json.loads(result.stdout); files, links = {}, {}
    def add(path):
        if path.is_symlink():
            links[str(path)] = os.readlink(path)
        if path.is_file():
            resolved = path.resolve(strict=True)
            if str(resolved) not in files:
                files[str(resolved)] = pin(resolved)
    rhome=Path(probe['R_home'])
    bases = [root/'library',root/'native/gsl-2.8',rhome] + [Path(p) for p in probe['libraries']]
    for name,path in probe['R_components'].items():
        if name!='doc':require(Path(path).is_dir(),'Effective R core component unavailable: '+path)
        if Path(path).is_dir():bases.append(Path(path).resolve(strict=True))
    for base in bases:
        require(base.is_dir(), 'Complete R/native provider root missing: ' + str(base))
        for directory, dirs, names in os.walk(base, followlinks=False):
            for name in list(dirs):
                path = Path(directory)/name
                if path.is_symlink():
                    links[str(path)] = os.readlink(path)
                    # Effective shared library directories are separately enumerated in .libPaths().
                    dirs.remove(name)
            for name in names:
                add(Path(directory)/name)
    root_files=sorted(files);root_links=dict(sorted(links.items()))
    for path in [rscript,root/'metadata/GITHUB-SOURCE-LOCKS.json',root/'metadata/GSL-SOURCE-LOCK.json',
                 root/'metadata/ORIGINAL-RUNTIME-LOAD.json']:
        add(path)
    # Bind every currently mapped shared object of the original interpreter probe.
    # Remaining package/native library files are already covered by the complete roots.
    mapped_code = '.libPaths(c('+json.dumps(str(root/'library'))+',.libPaths()));library(Azimuth);cat(readLines("/proc/self/maps"),sep="\\n")'
    mapped = subprocess.run([str(rscript),'--vanilla','-e',mapped_code],env=environment(root),capture_output=True,text=True,timeout=180)
    require(mapped.returncode == 0,'Original mapped-library probe failed')
    for line in mapped.stdout.splitlines():
        pieces = line.split(None,5)
        if len(pieces)==6 and pieces[5].startswith('/'):
            add(Path(pieces[5]))
    binding = dict(schema_version=1,profile=PROFILE,root=str(root),rscript=str(rscript),commits=COMMITS,
        probe=probe,probe_stderr=result.stderr,files=dict(sorted(files.items())),links=dict(sorted(links.items())),
        inventory_roots=sorted(set(str(p.resolve(strict=True)) for p in bases)),root_files=root_files,root_links=root_links,
        original_package_source_or_namespace_patched=False,shared_libraries_modified=False,
        software_download_or_install_executed=False,scientific_mapping_executed=False,
        hashes_are_execution_authentication=False,new_family_credit=0,whole_goal_complete=False)
    verify(root,binding);write(out,binding)
    print(json.dumps(dict(status='BOUND_ORIGINAL_RUNTIME_ONLY',files=len(files),links=len(links),bytes=sum(x['bytes'] for x in files.values()),analysis_executed=False)))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime',type=Path,required=True)
    parser.add_argument('--rscript',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    try:
        bind(args.runtime,args.rscript,args.out)
    except Exception as error:
        raise SystemExit('FAIL2: no runtime binding admitted. Finish separate permitted setup, inspect the exact original provider and use a NEW binding: '+str(error))
