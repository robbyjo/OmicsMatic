"""Stream the Griffith Lab 2024 archive and extract the six pooled reference RNA ctab sets and saved statistical results."""
import argparse
import hashlib
import json
import re
import tarfile
import urllib.request
from pathlib import Path

URL = "https://genomedata.org/rnaseq-tutorial/results/cbw2024/rnaseq-cbw-2024.tar.gz"

class DigestedStream:
    def __init__(self, response):
        self.response=response
        self.digest=hashlib.sha256()
        self.size=0

    def read(self, size=-1):
        chunk=self.response.read(size)
        self.digest.update(chunk)
        self.size+=len(chunk)
        return chunk

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    stored=[]; candidate=[]
    with urllib.request.urlopen(URL,timeout=180) as response:
        source=DigestedStream(response)
        with tarfile.open(fileobj=source,mode="r|gz",bufsize=1024*1024) as archive:
            for item in archive:
                if not item.isfile():continue
                name=item.name
                if "/ballgown/" in name or ".ctab" in name or "/stringtie/" in name:
                    if len(candidate)<120:candidate.append(name)
                hit=re.search(r"(?:^|/)expression/stringtie/ref_only/((?:UHR|HBR)_Rep[123])/((?:e2t|i2t|[eit]_data)\.ctab)$",name,re.I)
                result=re.search(r"(?:^|/)de/ballgown/ref_only/(UHR_vs_HBR_(?:gene|transcript)_results(?:_filtered|_sig)?\.tsv)$",name,re.I)
                if hit: dest=a.out/hit[1]/hit[2]
                elif result: dest=a.out/"reported"/result[1]
                else:continue
                raw=archive.extractfile(item).read()
                dest.parent.mkdir(exist_ok=True)
                with dest.open("xb") as f:f.write(raw)
                stored.append(dict(member=name,file=dest.relative_to(a.out).as_posix(),bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
        while source.read(1024*1024):pass
    (a.out/"acquisition.json").write_text(json.dumps(dict(url=URL,bytes=source.size,sha256=source.digest.hexdigest(),files=stored),indent=2)+"\n")
    if len(stored)<32: raise RuntimeError("Insufficient files; candidate paths: "+str(candidate[:18]))
    print(len(stored),"reference-only result and ctab files",flush=True)

if __name__=="__main__":
    main()
