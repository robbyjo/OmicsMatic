"""Install the upstream checked SRA Toolkit release privately and verify its executable versions."""
import argparse,hashlib,json,subprocess,tarfile,urllib.request
from pathlib import Path
BASE='https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.2.1/'
FILE='sratoolkit.3.2.1-ubuntu64.tar.gz'
def install(stage):
    p=stage/FILE
    md=urllib.request.urlopen(BASE+'md5sum.txt',timeout=45).read();(stage/'sratoolkit-md5.txt').write_bytes(md)
    expected=next(line.split()[0] for line in md.decode().splitlines() if line.endswith(FILE))
    assert expected=='f114f6203af72841f61bab018cdafa98'
    if not p.exists():urllib.request.urlretrieve(BASE+FILE,p)
    with p.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==expected
    with p.open('rb') as f:archive_sha=hashlib.file_digest(f,'sha256').hexdigest()
    with tarfile.open(p,'r:gz') as archive:archive.extractall(stage,filter='data')
    versions={}
    for name in ['vdb-validate','fasterq-dump','sra-stat']:
        binary=stage/'sratoolkit.3.2.1-ubuntu64/bin'/name
        value=subprocess.check_output([binary,'--version'],text=True).strip()
        assert '3.2.1' in value
        with binary.open('rb') as f:dig=hashlib.file_digest(f,'sha256').hexdigest()
        versions[name]=dict(version=value.split(':')[-1].strip(),sha256=dig)
    (stage/'sra-runtime.json').write_text(json.dumps(dict(source=BASE+FILE,md5=expected,sha256=archive_sha,binaries=versions),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args();install(a.stage.resolve())
