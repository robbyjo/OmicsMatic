"""Fetch the public RPE1 wild-type/mock ATAC accession and verify the authoritative NCBI SDL identity."""
from pathlib import Path
import concurrent.futures,hashlib,json,time,urllib.request
URL='https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR30621812/SRR30621812'
def get(stage):
    official='https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=SRR30621812'
    raw=urllib.request.urlopen(official,timeout=40).read();(stage/'ncbi-sdl.json').write_bytes(raw)
    f=next(x for x in json.loads(raw)['result'][0]['files'] if x['type']=='sra')
    n=int(f['size']);expected=f['md5'];assert (n,expected)==(7694463905,'fdac34f1aee2344b9d139e737d01a468')
    tmp=stage/'SRR30621812.sra.part';out=stage/'SRR30621812.sra'
    if not out.exists():
        with tmp.open('wb') as dest:dest.truncate(n)
        chunk=32*1024*1024
        def one(start):
            end=min(start+chunk,n)-1
            for i in range(5):
                try:
                    req=urllib.request.Request(URL,headers={'Range':f'bytes={start}-{end}','User-Agent':'OmicsMatic chromatin study'})
                    with urllib.request.urlopen(req,timeout=90) as response:
                        assert response.status==206 and response.headers['Content-Range']==f'bytes {start}-{end}/{n}'
                        data=response.read(end-start+2)
                    assert len(data)==end-start+1
                    with tmp.open('r+b') as file:file.seek(start);file.write(data)
                    return
                except OSError:
                    if i==4:raise
                    time.sleep(1+i)
        with concurrent.futures.ThreadPoolExecutor(12) as pool:list(pool.map(one,range(0,n,chunk)))
        with tmp.open('rb') as file:assert hashlib.file_digest(file,'md5').hexdigest()==expected
        tmp.rename(out)
    with out.open('rb') as file:assert hashlib.file_digest(file,'md5').hexdigest()==expected
    with out.open('rb') as file:s=hashlib.file_digest(file,'sha256').hexdigest()
    assert s=='c9744ece6fd93954c652a72fa4237b4a32d021759b2add36204f23d50fff918e'
    (stage/'sra-source.json').write_text(json.dumps(dict(source=URL,official_descriptor=official,run='SRR30621812',scope='GSM8506788 human RPE1 wild-type mock control ATAC',bytes=n,md5=expected,sha256=s),indent=2)+'\n')
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args();get(a.stage.resolve())
