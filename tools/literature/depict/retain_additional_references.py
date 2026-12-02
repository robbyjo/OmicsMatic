"""Retain additional release 194 input references before retiring the mixed software installer."""
import argparse
from collections import Counter
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import posixpath
import subprocess
import tarfile

from mirror_references import PREFIX, SOURCE, fingerprint, member
from prepare_release import BACKGROUND, SHA, SIZE, hashfile

OBJECT='references/depict-v1-rel194/additional-preparation-v1/additional-references.tar.gz'


class HashReader:
    def __init__(self,stream):
        self.stream=stream
        self.digest=hashlib.sha256()

    def read(self,size):
        block=self.stream.read(size)
        self.digest.update(block)
        return block


def references(archive,earlier,bundle):
    if hashfile(archive)!=SHA or archive.stat().st_size!=SIZE:
        raise ValueError('Release archive differs from the authors’ pinned original')
    known={n:row for n,row in earlier['files'].items() if row['kind']=='reference'}
    if earlier['source_sha256']!=SHA or len(known)!=510: raise ValueError('Invalid first reference bundle manifest')
    records={}
    seen=set()
    excluded=Counter()
    groups=Counter()
    declared=set()
    links={}
    # Keep the supplied compressed permutation/null files byte for byte. The
    # source stream contains hundreds of thousands of extra clumping artifacts.
    with bundle.open('xb') as dst,subprocess.Popen(['gzip','-dc','--',str(archive)],stdout=subprocess.PIPE) as inflate:
        with subprocess.Popen(['gzip','-1','-n','-c'],stdin=subprocess.PIPE,stdout=dst) as compress:
            with tarfile.open(mode='r|',fileobj=inflate.stdout,bufsize=1<<20) as original,tarfile.open(mode='w|',fileobj=compress.stdin,format=tarfile.GNU_FORMAT,bufsize=1<<20) as out:
                for m in original:
                    original.members.clear()
                    if m.name.startswith('DEPICT/data/backgrounds/nloci'):
                        declared.add(m.name.split('/')[3])
                    if not m.name.startswith('DEPICT/data/') or m.isdir(): continue
                    n=m.name.removeprefix('DEPICT/')
                    parts=PurePosixPath(n).parts
                    if '..' in parts or '\\' in n or n in seen:
                        raise ValueError('Duplicate or unusual data member: '+n)
                    seen.add(n)
                    if m.issym() or m.islnk():
                        relative=(posixpath.join(posixpath.dirname(m.name),m.linkname) if m.issym() else m.linkname)
                        links[n]=dict(type='symbolic' if m.issym() else 'hard',original_link=m.linkname,
                                      archive_target=posixpath.normpath(relative).removeprefix('DEPICT/'))
                        continue
                    if not m.isfile(): raise ValueError('Unrecognized archive member: '+n)
                    if n in known: continue
                    if n.endswith(('.clumped','.log','.nosex')) or PurePosixPath(n).name.startswith('.'):
                        excluded[PurePosixPath(n).suffix]+=1
                        continue
                    with original.extractfile(m) as stream:
                        hashing=HashReader(stream)
                        member(out,n,hashing,m.size)
                    out.members.clear()
                    records[n]=(m.size,hashing.digest.hexdigest())
                    if parts[1]=='backgrounds' and parts[2].startswith('nloci'):
                        if not parts[-1].startswith('permutation') or not parts[-1].endswith('.txt.gz'):
                            raise ValueError('Unexpected background file: '+n)
                        groups[parts[2]]+=1
                if not known.keys()<=seen or len(declared)!=509 or len(groups)!=506 or BACKGROUND in groups:
                    raise ValueError('Incomplete original data population')
                index=''.join(f'{sha}\t{size}\t{n}\n' for n,(size,sha) in sorted(records.items())).encode()
                member(out,'reference-members.tsv',io.BytesIO(index),len(index))
                for link in links.values():
                    link['target_in_verified_references']=link['archive_target'] in known or link['archive_target'] in records
                link_index=(json.dumps(links,indent=2,sort_keys=True)+'\n').encode()
                member(out,'reference-links.json',io.BytesIO(link_index),len(link_index))
            compress.stdin.close()
            if compress.wait()!=0: raise ValueError('Data compression failed')
        while inflate.stdout.read(1<<20): pass
        if inflate.wait()!=0: raise ValueError('Original archive read failed')
    # Validate every member recovered from the new byte stream.
    remaining=dict(records)
    remaining['reference-members.tsv']=(len(index),hashlib.sha256(index).hexdigest())
    remaining['reference-links.json']=(len(link_index),hashlib.sha256(link_index).hexdigest())
    with subprocess.Popen(['gzip','-dc','--',str(bundle)],stdout=subprocess.PIPE) as proc:
        with tarfile.open(mode='r|',fileobj=proc.stdout,bufsize=1<<20) as tar:
            for m in tar:
                tar.members.clear()
                with tar.extractfile(m) as src: digest=hashlib.file_digest(src,'sha256').hexdigest()
                if remaining.pop(m.name,None)!=(m.size,digest): raise ValueError('Packed member differs: '+m.name)
        while proc.stdout.read(1<<20): pass
        if proc.wait()!=0 or remaining: raise ValueError('Incomplete data-only bundle readback')
    return dict(reference_files=len(records),reference_bytes=sum(row[0] for row in records.values()),additional_background_groups=len(groups),
                additional_groups_with_at_least_450_files=sum(v>=450 for v in groups.values()),
                groups_below_450_files={k:groups[k] for k in sorted(declared-{BACKGROUND}) if groups[k]<450},
                previously_verified_reference_files=len(known),excluded_software_intermediates=dict(excluded),
                membership_index_sha256=hashlib.sha256(index).hexdigest(),original_links=links,
                link_handling='Original archive links are recorded as metadata. No external path is followed. Restore an internal alias only after verifying its target.')


def run(archive,manifest,work,approved):
    if approved!=PREFIX: raise ValueError('Supply the approved project reference prefix')
    work.mkdir(mode=0o700)
    bundle=work/'additional-references.tar.gz'
    counts=references(archive,json.loads(manifest.read_bytes()),bundle)
    with bundle.open('rb') as stream: local=fingerprint(stream)
    uri=approved+OBJECT
    env=dict(os.environ,CLOUDSDK_CORE_DISABLE_PROMPTS='1',CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED='False')
    cmd=['gcloud','storage','objects','describe',uri,'--raw','--format=json']
    state=subprocess.run(cmd,capture_output=True,text=True,env=env)
    if state.returncode:
        if '404' not in state.stderr: raise RuntimeError(state.stderr)
        subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(bundle),uri],env=env,check=True)
        state=subprocess.run(cmd,env=env,capture_output=True,text=True,check=True)
    cloud=json.loads(state.stdout)
    if local['bytes']!=int(cloud['size']) or local['md5']!=cloud['md5Hash']:
        raise ValueError('Existing generation differs. Keep all original inputs.')
    versioned=uri+'#'+str(cloud['generation'])
    with subprocess.Popen(['gcloud','storage','cat',versioned],stdout=subprocess.PIPE,env=env) as proc:
        verified=fingerprint(proc.stdout)
        if proc.wait()!=0 or verified!=local:raise ValueError('Complete generation readback failed')
    record=dict(counts,source_url=SOURCE,source_bytes=SIZE,source_sha256=SHA,uri=uri,generation=str(cloud['generation']),
                bundle=local,crc32c=cloud['crc32c'],full_generation_readback=True,contains_provider_software=False,
                restore='Copy '+versioned+' into a new location, verify its size/SHA-256, extract to an empty directory, and check paths, lengths and SHA-256 against reference-members.tsv.',
                scope='Original additional reference data from the public distribution, including other prepared background sizes, null GWAS, genotype panels and LD collection. These assets have storage validation only.')
    (work/'ADDITIONAL-REFERENCE-GCS.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('release_manifest',type=Path)
    p.add_argument('new_work',type=Path)
    p.add_argument('--approved-prefix',required=True)
    a=p.parse_args()
    run(a.archive,a.release_manifest,a.new_work,a.approved_prefix)
