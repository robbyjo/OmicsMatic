"""Restore the authentic human v1.10 CTAT release using checked, restartable HTTP ranges."""
from concurrent.futures import ThreadPoolExecutor
import hashlib,os,subprocess,sys,time,urllib.request
from pathlib import Path
NAME="GRCh37_gencode_v19_CTAT_lib_Mar012021.plug-n-play.tar.gz"
URL="https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/__genome_libs_StarFv1.10/"+NAME
SIZE=30710673705
MD5="3c747d7a80220e20b15bd2e16ca0a2ed"

def main(d):
    assert urllib.request.urlopen(URL+".md5sum").read().decode().split()[0]==MD5
    a=d/NAME
    marks=d/"range-status"
    marks.mkdir(exist_ok=True)
    chunk=64*1024**2
    with a.open("ab") as f:f.truncate(SIZE)
    fd=os.open(a,os.O_WRONLY)
    def fetch(i):
        start=i*chunk;end=min(SIZE,start+chunk)-1
        mark=marks/str(i)
        if mark.is_file():return
        for attempt in range(4):
            try:
                req=urllib.request.Request(URL,headers={"Range":f"bytes={start}-{end}"})
                with urllib.request.urlopen(req,timeout=100) as resp:
                    assert resp.status==206 and resp.headers.get("Content-Range")==f"bytes {start}-{end}/{SIZE}"
                    pos=start
                    while True:
                        data=resp.read(1024**2)
                        if not data:break
                        assert os.pwrite(fd,data,pos)==len(data);pos+=len(data)
                    assert pos==end+1
                mark.touch();return
            except Exception:
                if attempt==3:raise
                time.sleep(1+2*attempt)
    try:
        with ThreadPoolExecutor(max_workers=6) as pool:list(pool.map(fetch,range((SIZE+chunk-1)//chunk)))
    finally:os.close(fd)
    with a.open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()==MD5
    print("official MD5 verified",flush=True)
    (d/"ctat-extracted").mkdir(exist_ok=True)
    subprocess.run(["tar","xzf",str(a),"-C",str(d/"ctat-extracted")],check=True)
    print("complete",flush=True)

if __name__=="__main__":main(Path(sys.argv[1]).resolve())
