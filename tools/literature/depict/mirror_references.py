"""Publish data-only DEPICT references create-only and read back the entire exact GCS generation."""
import argparse
import base64
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tarfile

from prepare_release import SHA, hashfile, selected

PREFIX='gs://fhs-data/joehanes/omicsmatic/'
OBJECT='references/depict-v1-rel194/enrichment-ldl49-v1/references.tar.gz'
SOURCE='https://drive.google.com/file/d/0B3TrbUOwncN-NG9nTFdDbC1rNXc/view?resourcekey=0-Jts51YpkcZcGpvsOP29Kfw'


def member(tar,name,stream,size):
    info=tarfile.TarInfo(name)
    info.mode=0o600
    info.size=size
    tar.addfile(info,stream)


def fingerprint(stream):
    sha,md5=hashlib.sha256(),hashlib.md5()
    size=0
    for block in iter(lambda:stream.read(1<<20),b''):
        sha.update(block)
        md5.update(block)
        size+=len(block)
    return dict(bytes=size,sha256=sha.hexdigest(),md5=base64.b64encode(md5.digest()).decode())


def mirror(release,work,approved):
    if approved!=PREFIX or not work.parent.is_dir():
        raise ValueError('Supply the approved project reference prefix and a new local work directory.')
    work.mkdir(mode=0o700)
    manifest=json.loads((release/'release-manifest.json').read_bytes())
    if manifest['source_sha256']!=SHA:
        raise ValueError('Source archive differs from release 194.')
    refs={name:row for name,row in manifest['files'].items() if row['kind']=='reference'}
    if not refs or any(not name.startswith('data/') or selected(name)!='reference' for name in refs):
        raise ValueError('Unexpected reference membership.')
    ref_manifest=dict(release='DEPICT v1 rel194',source_url=SOURCE,source_bytes=manifest['source_bytes'],source_sha256=SHA,
                      files=refs,absent_original_background_ids=manifest['absent_original_background_ids'])
    body=(json.dumps(ref_manifest,sort_keys=True,indent=2)+'\n').encode()
    bundle=work/'references.tar.gz'
    with bundle.open('xb') as dest,gzip.GzipFile(filename='',mode='wb',fileobj=dest,compresslevel=1,mtime=0) as gz:
        with tarfile.open(mode='w|',fileobj=gz,format=tarfile.GNU_FORMAT) as tar:
            member(tar,'reference-manifest.json',io.BytesIO(body),len(body))
            for name,row in sorted(refs.items()):
                path=release/name
                if path.is_symlink() or not path.resolve(strict=True).is_relative_to(release) or hashfile(path)!=row['sha256'] or path.stat().st_size!=row['bytes']:
                    raise ValueError('Local reference changed: '+name)
                with path.open('rb') as src:
                    member(tar,name,src,row['bytes'])
    # Read every packed member and compare it to the immutable source slice.
    readback={}
    with tarfile.open(bundle,'r|gz',bufsize=1<<20) as tar:
        for m in tar:
            if not m.isfile() or m.name in readback:
                raise ValueError('Unexpected packed member.')
            readback[m.name]=fingerprint(tar.extractfile(m))
    expected={n:(v['bytes'],v['sha256']) for n,v in refs.items()}
    expected['reference-manifest.json']=(len(body),hashlib.sha256(body).hexdigest())
    if {n:(v['bytes'],v['sha256']) for n,v in readback.items()}!=expected:
        raise ValueError('Packed reference differs.')
    with bundle.open('rb') as stream:
        local=fingerprint(stream)
    uri=approved+OBJECT
    env=dict(os.environ,CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED='False',CLOUDSDK_CORE_DISABLE_PROMPTS='1')
    def describe():
        return subprocess.run(['gcloud','storage','objects','describe',uri,'--raw','--format=json'],env=env,text=True,capture_output=True)
    state=describe()
    if state.returncode:
        if 'not found' not in state.stderr.lower() and '404' not in state.stderr:
            raise RuntimeError('GCS object lookup failed: '+state.stderr)
        upload=subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(bundle),uri],env=env)
        state=describe()
        if upload.returncode and state.returncode:
            raise RuntimeError('Create-only transfer failed. Keep local references and check access or capacity.')
    state.check_returncode()
    cloud=json.loads(state.stdout)
    if int(cloud['size'])!=local['bytes'] or cloud.get('md5Hash')!=local['md5']:
        raise ValueError('GCS object differs from the expected bundle. The existing object was preserved.')
    versioned=uri+'#'+str(cloud['generation'])
    with subprocess.Popen(['gcloud','storage','cat',versioned],stdout=subprocess.PIPE,env=env) as proc:
        remote=fingerprint(proc.stdout)
        if proc.wait()!=0 or remote!=local:
            raise ValueError('Full exact-generation readback failed. Retain local references.')
    receipt=dict(release=manifest['release'],source_url=SOURCE,source_sha256=SHA,source_bytes=manifest['source_bytes'],
        reference_files=len(refs),reference_bytes=sum(row['bytes'] for row in refs.values()),bundle=local,uri=uri,
        generation=str(cloud['generation']),crc32c=cloud['crc32c'],full_generation_readback=True,
        absent_original_background_ids=manifest['absent_original_background_ids'],includes_installed_runtimes=False,
        restore='gcloud storage cp "'+versioned+'" references.tar.gz ; validate bundle size/SHA-256 and all members against reference-manifest.json.')
    with (work/'REFERENCE-GCS.json').open('x',encoding='utf8') as stream:
        json.dump(receipt,stream,indent=2)
        stream.write('\n')
    print(json.dumps(receipt))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    parser.add_argument('new_work',type=Path)
    parser.add_argument('--approved-prefix',required=True)
    args=parser.parse_args()
    mirror(args.release.resolve(strict=True),args.new_work.resolve(),args.approved_prefix)
