"""Install the study's MIT-licensed Linux build against an existing HTSlib 1.11 library."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
from urllib.request import urlopen

TAG='8d1a77e2200807e4f8306fd89f70b2367d5789f1'
SOURCES={'MethylDackel-0.5.2.tar.gz':'https://codeload.github.com/dpryan79/MethylDackel/tar.gz/'+TAG,
         'methyldackel-0.5.2-h047f149_1.tar.bz2':'https://conda.anaconda.org/bioconda/linux-64/methyldackel-0.5.2-h047f149_1.tar.bz2'}

def sha(file):
    with file.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workspace',type=Path);p.add_argument('prefix',type=Path);p.add_argument('htslib_dir',type=Path)
    a=p.parse_args();root=a.workspace.resolve();prefix=a.prefix.resolve();lib=a.htslib_dir.resolve()
    if not (lib/'libhts.so.3').is_file():raise FileNotFoundError('Supply an HTSlib 1.11 library directory containing libhts.so.3')
    os.umask(0o077)
    files=root/'downloads';files.mkdir(exist_ok=True,parents=True)
    for name,url in SOURCES.items():
        target=files/name
        if not target.exists():
            with urlopen(url,timeout=120) as src,target.open('xb') as dst:shutil.copyfileobj(src,dst)
    name='methyldackel-0.5.2-h047f149_1.tar.bz2'
    meta=json.load(urlopen('https://api.anaconda.org/package/bioconda/methyldackel'))
    release=next(f for f in meta['files'] if f['basename']=='linux-64/'+name)
    with (files/name).open('rb') as f: assert hashlib.file_digest(f,'md5').hexdigest()==release['md5']
    (prefix/'bin').mkdir(exist_ok=True,parents=True);(prefix/'libexec').mkdir(exist_ok=True)
    native=prefix/'libexec/MethylDackel-0.5.2'
    with tarfile.open(files/name) as tar:
        with tar.extractfile('bin/MethylDackel') as stream:payload=stream.read()
        if native.is_file():
            if native.read_bytes()!=payload:raise ValueError('Existing executable differs from original distribution')
        else:native.write_bytes(payload)
        packaging=json.load(tar.extractfile('info/index.json'))
    native.chmod(0o755)
    link=prefix/'lib'
    if link.exists() and link.resolve()!=lib:raise ValueError('Existing runtime uses another library prefix')
    if not link.exists():link.symlink_to(lib,target_is_directory=True)
    launcher=prefix/'bin/MethylDackel'
    launcher.write_text('#!/bin/sh\nd=$(CDPATH= cd -- "$(dirname -- "$(readlink -f -- "$0")")/.." && pwd)\nLD_LIBRARY_PATH="$d/lib" exec "$d/libexec/MethylDackel-0.5.2" "$@"\n')
    launcher.chmod(0o755)
    banner=subprocess.check_output([launcher,'--version'],text=True).strip()
    assert banner=='0.5.2 (using HTSlib version 1.11)'
    upstream=root/'source';upstream.mkdir(exist_ok=True)
    if not (upstream/'tests/test.py').exists():
        subprocess.run(['tar','-xf',str(files/'MethylDackel-0.5.2.tar.gz'),'-C',str(upstream),'--strip-components=1'],check=True)
    controls=root/'direct/upstream-tests'
    if not controls.exists():shutil.copytree(upstream/'tests',controls)
    shim=controls.parent/'MethylDackel'
    if not shim.exists():shim.symlink_to(launcher)
    with (controls/'official-tests.log').open('w') as log:
        subprocess.run(['python3','test.py'],cwd=controls,stdout=log,stderr=subprocess.STDOUT,check=True)
    assert (controls/'official-tests.log').read_text().strip().endswith('Finished correctly')
    report=dict(status='PASS',original_version=banner,study_source_commit='bf4280b304215de76843e9d646c92d1e1fa6d106',tag='0.5.2',
        commit=TAG,license='MIT',original_bioconda_package=packaging,upstream_test_profiles=9,all_original_assertions_passed=True,
        binary_sha256=sha(native),libhts_sha256=sha(lib/'libhts.so.3'),source_license_sha256=sha(upstream/'LICENSE'),
        source_archives={n:dict(source=u,sha256=sha(files/n),bytes=(files/n).stat().st_size) for n,u in SOURCES.items()},
        reference_prefix='$HOME/.local/opt/omicsmatic/methyldackel/0.5.2',shared_htslib='$HOME/.local/opt/omicsmatic/bwa-meth/0.2.2/lib',
        study_methyldackel_commands=['extract -o PREFIX reference.fa marked.bam','mbias reference.fa marked.bam PREFIX --txt'])
    (root/'ORIGINAL-RUNTIME.json').write_text(json.dumps(report,indent=2)+'\n')
    print(banner,report['binary_sha256'])

if __name__=='__main__':main()
