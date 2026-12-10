"""Fetch one public ENA submission in bounded, verified byte ranges and confirm its authoritative whole-file MD5."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

def fetch(path, remote, length, md5):
    origin = urllib.parse.quote(remote, safe='/:')
    n = 8 * 1024 * 1024
    part = path.with_suffix(path.suffix + '.part')
    with part.open('wb') as handle:
        handle.truncate(length)
    lock = threading.Lock()
    def get(start):
        end = min(start+n, length)-1
        for attempt in range(10):
            try:
                scheme = 'http' if attempt % 2 == 0 else 'https'
                request = urllib.request.Request(scheme+'://'+origin, headers={'Range':f'bytes={start}-{end}', 'User-Agent':'OmicsMatic public research data'})
                with urllib.request.urlopen(request, timeout=65) as response:
                    if response.status == 206:
                        assert response.getheader('Content-Range') == f'bytes {start}-{end}/{length}'
                    elif not (start == 0 and end+1 == length and response.status == 200):
                        raise ValueError('Server did not supply requested byte range')
                    data = response.read(end-start+2)
                assert len(data) == end-start+1
                with lock, part.open('r+b') as handle:
                    handle.seek(start); handle.write(data)
                return len(data)
            except (OSError,ValueError,AssertionError) as exc:
                if attempt == 9:raise
                time.sleep(1+attempt)
    with concurrent.futures.ThreadPoolExecutor(6) as executor:
        copied = sum(executor.map(get, range(0, length,n)))
    assert copied == length
    with part.open('rb') as handle:
        assert hashlib.file_digest(handle, 'md5').hexdigest() == md5
    part.replace(path)
    print(path, length, md5, flush=True)


def main():
    a=argparse.ArgumentParser();a.add_argument('metadata',type=Path);a.add_argument('run');a.add_argument('directory',type=Path);args=a.parse_args()
    row=next(r for r in json.loads(args.metadata.read_bytes()) if r['run_accession']==args.run)
    for source,n,h in reversed(list(zip(row['submitted_ftp'].split(';'),row['submitted_bytes'].split(';'),row['submitted_md5'].split(';')))):
        leaf = source.rsplit('/',1)[-1].lower()
        ext = next((ext for ext in ('.cram.crai','.crai','.cram','.bam.bai','.bai','.bam') if leaf.endswith(ext)),None)
        if ext is None:raise ValueError('Unexpected source data format: '+leaf)
        if ext in ('.bai','.crai'):ext = '.bam'+ext if ext=='.bai' else '.cram'+ext
        name=args.run+ext
        fetch(args.directory/name,source,int(n),h)

if __name__=='__main__':main()
