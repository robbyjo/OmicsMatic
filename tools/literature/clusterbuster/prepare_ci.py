"""Prepare an isolated original-scanner prerequisite on native Windows/Linux CI hosts."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import urllib.request
import urllib.error


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    out=a.out.resolve();out.mkdir();repo=Path(__file__).resolve().parents[3]
    helper=repo/'src/main/resources/org/jlinalg/omics/clusterbuster/prepare_runtime.py'
    if os.name=='nt':
        url='https://github.com/skeeto/w64devkit/releases/download/v2.11.0/w64devkit-x64-2.11.0.7z.exe'
        expected='54c2bb9962e8a30c8270e34c5efc3d5fee579f53087fa7d435b95fbba2af7b2b'
        archive=out/'w64devkit-x64-2.11.0.7z.exe'
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'OmicsMatic-private-compiler-preparation'}),timeout=60) as src,archive.open('xb') as dst:
            count=0
            while True:
                block=src.read(1024*1024)
                if not block:break
                count+=len(block);assert count<=68801240;dst.write(block)
        assert count==68801240 and hashlib.sha256(archive.read_bytes()).hexdigest()==expected
        seven=shutil.which('7z') or 'C:/Program Files/7-Zip/7z.exe';assert Path(seven).is_file(),'Permitted 7-Zip extraction prerequisite unavailable'
        listing=subprocess.run([seven,'l','-slt',str(archive)],capture_output=True,text=True,check=True).stdout
        entries=listing.split('----------',1)[1].strip().split('\n\n');size=0
        for block in entries:
            fields=dict(line.split(' = ',1) for line in block.splitlines() if ' = ' in line)
            name=fields['Path'].replace('\\','/');rel=PurePosixPath(name)
            assert not rel.is_absolute() and rel.parts[0]=='w64devkit' and '..' not in rel.parts and ':' not in name
            assert not fields.get('Symbolic Link') and not fields.get('Hard Link');size+=int(fields.get('Size','0'))
        assert len(entries)<30000 and size<2_000_000_000
        subprocess.run([seven,'x','-y','-o'+str(out/'compiler'),str(archive)],check=True,capture_output=True)
        compiler=out/'compiler/w64devkit/bin/g++.exe'
    else:
        path=shutil.which('g++');assert path,'Native GNU C++ prerequisite missing; skip dependent analysis if installation is forbidden'
        compiler=Path(path).resolve()
    subprocess.run([sys.executable,'-B',str(helper),'--fetch-source','--out',str(out/'source')],check=True)
    subprocess.run([sys.executable,'-B',str(helper),'--build','--source',str(out/'source'),'--compiler',str(compiler),'--out',str(out/'runtime')],check=True)
    print(json.dumps(dict(status='PRIVATE_ORIGINAL_CLUSTERBUSTER_CI_PREREQUISITE_READY',runtime=str(out/'runtime'),
        global_environment_changed=False,local_wsl_created_or_enabled=False,upstream_source_or_binary_published=False)))


if __name__=='__main__':
    try:main()
    except Exception as error:
        unavailable=isinstance(error,(PermissionError,FileNotFoundError,urllib.error.URLError)) or isinstance(error,subprocess.CalledProcessError) and error.returncode==3
        code=3 if unavailable else 2
        print(('SKIP3 ANALYSIS SKIPPED: ' if code==3 else 'FAIL2 NO RUNTIME ADMITTED: ')+str(error),file=sys.stderr)
        print('REQUIRED ACTION: Read prerequisite diagnostics. Provide a permitted exact source/compiler/runtime separately if download, installation or execution is forbidden. Diagnose integrity/build/process failures before retrying NEW paths. Dependent analysis was not started; local WSL stays disabled.',file=sys.stderr)
        sys.exit(code)
