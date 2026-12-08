"""Archive only the MIT framework release as a versioned, recoverable public prerequisite."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('workspace',type=Path);args=p.parse_args()
    root=args.workspace.resolve()
    meta=json.load(urlopen('https://pypi.org/pypi/open-cravat/3.2.4/json'))
    sdist=next(f for f in meta['urls'] if f['packagetype']=='sdist')
    archive=root/sdist['filename']
    with urlopen(sdist['url'],timeout=120) as src, archive.open('wb') as dst:
        while block:=src.read(1048576):dst.write(block)
    with archive.open('rb') as src:
        digest=hashlib.file_digest(src,'sha256').hexdigest()
    assert digest==sdist['digests']['sha256'] and archive.stat().st_size==sdist['size']
    uri='gs://fhs-data/joehanes/omicsmatic/references/vest4/open-cravat-3.2.4/'+archive.name
    if subprocess.run(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],capture_output=True).returncode:
        subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(archive),uri],check=True)
    info=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',uri,'--format=json']))
    obj=uri+'#'+str(info['generation'])
    with subprocess.Popen(['gcloud','storage','cat',obj],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,'sha256').hexdigest()==digest and proc.wait()==0
    assert int(info['size'])==archive.stat().st_size
    report=dict(status='PASS',source=sdist['url'],framework='OpenCRAVAT 3.2.4',license='MIT',uri=uri,
          generation=str(info['generation']),bytes=archive.stat().st_size,sha256=digest,crc32c=info.get('crc32c_hash') or info['crc32c'],
          full_generation_readback=True,restore=['gcloud','storage','cp',obj,archive.name],
          module_restoration='Restore VEST4 from the original provider using original_install.py and verify ORIGINAL-RUNTIME.json. Its data stay in the private academic installation.')
    (root/'ORIGINAL-REFERENCES.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
