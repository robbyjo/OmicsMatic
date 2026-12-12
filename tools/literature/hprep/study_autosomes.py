"""Fetch remaining public autosomal cis BGZF groups by exact Pairix 004 offsets."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,hashlib,os,struct,urllib.request,time,sys

def remote(url,start,end,etag,dest=None):
    for retry in range(4):
        try:
            req=urllib.request.Request(url,headers={'Range':f'bytes={start}-{end}','If-Match':etag})
            with urllib.request.urlopen(req,timeout=140) as response:
                assert response.status==206 and response.headers['Content-Range'].startswith(f'bytes {start}-{end}/') and response.headers['ETag']==etag
                if dest is None:
                    b=response.read();assert len(b)==end-start+1;return b
                sha=hashlib.sha256()
                with dest.open('wb') as out:
                    while block:=response.read(4*1024**2):out.write(block);sha.update(block)
                assert dest.stat().st_size==end-start+1
                return sha.hexdigest()
        except Exception:
            if retry==3: raise
            time.sleep(2**retry)

def main():
    root=Path(sys.argv[1]);bounds=json.loads((root/'all-autosomal-index.json').read_bytes());sources={r['accession']:r for r in json.loads((root/'ranges.json').read_bytes())}
    extra=root/'autosome-ranges';extra.mkdir(exist_ok=True)
    def fetch(task):
        acc,chrom,lo,hi,etag=task
        folder=extra/acc;folder.mkdir(exist_ok=True);path=folder/(chrom+'.bgzf');rec=folder/(chrom+'.json')
        if rec.is_file():
            done=json.loads(rec.read_bytes())
            with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==done['sha256']
            return done
        url=sources[acc]['source_url'];first=lo>>16;last=hi>>16
        header=remote(url,last,last+17,etag);assert header[:4]==b'\x1f\x8b\x08\x04'
        end=last+struct.unpack_from('<H',header,16)[0]
        sha=remote(url,first,end,etag,path)
        item=dict(accession=acc,chromosome=chrom,filename=path.name,source_url=url,etag=etag,source_full_bytes=sources[acc]['full_source_bytes'],source_full_md5=sources[acc]['source_md5'],begin_virtual=lo,end_virtual=hi,begin_byte=first,end_byte_inclusive=end,bytes=path.stat().st_size,sha256=sha)
        rec.write_text(json.dumps(item,indent=2)+'\n')
        return item
    tasks=[]
    for acc,d in bounds.items():
        h=urllib.request.urlopen(urllib.request.Request(sources[acc]['source_url'],method='HEAD'),timeout=50)
        assert int(h.headers['Content-Length'])==sources[acc]['full_source_bytes'];etag=h.headers['ETag'];h.close()
        for chrom,(lo,hi) in sorted(d.items(),key=lambda x:int(x[0][3:])):
            if chrom not in ('chr1','chr21'):tasks.append((acc,chrom,lo,hi,etag))
    assert len(tasks)==240
    with ThreadPoolExecutor(max_workers=6) as pool:
        out=[]
        for idx,done in enumerate(pool.map(fetch,tasks),1):
            out.append(done)
            if idx%20==0:print(idx,len(tasks),flush=True)
    (root/'all-additional-ranges.json').write_text(json.dumps(out,indent=2)+'\n');print('actual bytes',sum(i['bytes'] for i in out),flush=True)
if __name__=='__main__':main()
