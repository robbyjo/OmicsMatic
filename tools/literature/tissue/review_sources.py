"""Recover two individually named public mouse spatial benchmarks from the authors' immutable archive."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import concurrent.futures
import time
import tarfile
import urllib.request


def main(root):
    root.mkdir(exist_ok=True)
    endpoint = "https://zenodo.org/records/8259942/files/DataUploadFinal.tar.gz?research=mouse-calibration"
    metadata = json.loads(urllib.request.urlopen("https://zenodo.org/api/records/8259942/files").read())
    item = next(x for x in metadata["entries"] if x["key"] == "DataUploadFinal.tar.gz")
    digest = hashlib.md5()
    total = 0

    # Read explicit validated byte ranges. Large unbounded web-cache downloads may end before EOF.
    size=item["size"]; part=8*1024*1024
    def get(offset):
        end=min(size,offset+part)-1
        for attempt in range(5):
            try:
                url=endpoint+"&block="+str(offset)+"&attempt="+str(attempt)
                request=urllib.request.Request(url,headers={"User-Agent":"OmicsMatic/0.4.1","Range":f"bytes={offset}-{end}"})
                with urllib.request.urlopen(request,timeout=90) as response:
                    assert response.status==206 and response.headers["Content-Range"]==f"bytes {offset}-{end}/{size}"
                    data=response.read()
                assert len(data)==end-offset+1
                return data
            except Exception:
                if attempt==4:raise
                time.sleep(1+attempt)
    class Reader:
        def __init__(self, pool):
            self.window=4
            self.next=0
            self.remaining=b""
            self.jobs={i:pool.submit(get,i) for i in range(0,min(self.window*part,size),part)}
            self.pool=pool
        def read(self,n):
            nonlocal total
            while len(self.remaining)<n and self.next<size:
                chunk=self.jobs.pop(self.next).result()
                self.remaining+=chunk
                following=self.next+self.window*part
                if following<size:self.jobs[following]=self.pool.submit(get,following)
                self.next+=part
            result,self.remaining=self.remaining[:n],self.remaining[n:]
            digest.update(result);total+=len(result)
            return result
    sources = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        reader=Reader(pool)
        with tarfile.open(fileobj=reader, mode="r|gz", bufsize=2**20) as archive:
            for entry in archive:
                name = Path(entry.name)
                if not entry.isfile() or name.parent.name not in ("Dataset3","Dataset11"):
                    continue
                if name.name not in ("Spatial_count.txt","Locations.txt","scRNA_count.txt") or entry.name in sources:
                    continue
                key = name.parent.name+"/"+name.name
                target = root/(key+".gz");target.parent.mkdir(exist_ok=True)
                sha = hashlib.sha256()
                with archive.extractfile(entry) as source, target.open("wb") as file, gzip.GzipFile(fileobj=file,mode="wb",compresslevel=1,mtime=0) as out:
                    while block := source.read(2**20):
                        sha.update(block);out.write(block)
                sources[key] = {"tar_member":entry.name,"bytes":entry.size,"sha256":sha.hexdigest()}
                print(key,entry.size,flush=True)
                if len(sources)==6:
                    # All selected real mouse members are complete. Reread the remaining compressed
                    # bytes for the publisher checksum without inflating unrelated cohorts.
                    break
        while reader.read(2**20):
            pass
    assert total == item["size"] and "md5:"+digest.hexdigest() == item["checksum"] and len(sources)==6
    (root/"input-sources.json").write_text(json.dumps(dict(doi="10.5281/zenodo.8259942",archive_bytes=total,archive_md5=digest.hexdigest(),sources=sources),indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("directory",type=Path)
    main(p.parse_args().directory)
