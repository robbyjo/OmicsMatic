"""Count physical fragments in one deposited mate or read-name list; never retain read sequences."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import time
import zlib
import requests


def count(root, item):
    name=item["key"]; path=root/"data"/(name+".count.json")
    if path.is_file():
        existing=json.loads(path.read_text())
        if existing["md5"]==item["checksum"].split(":")[1] and existing["bytes"]==item["size"]:return existing
    for attempt in range(5):
        try:
            h=hashlib.sha256();m=hashlib.md5();n=lines=blocks=0;last=b""
            with requests.get(item["links"]["self"],stream=True,timeout=(20,120)) as r:
                r.raise_for_status();d=zlib.decompressobj(31)
                for chunk in r.raw.stream(1<<18,decode_content=False):
                    h.update(chunk);m.update(chunk);n+=len(chunk)
                    while chunk:
                        if d.eof:d=zlib.decompressobj(31);blocks+=1
                        expanded=d.decompress(chunk);chunk=d.unused_data
                        lines+=expanded.count(b"\n")
                        if expanded:last=expanded[-1:]
                assert d.eof and last==b"\n"
            assert n==item["size"] and m.hexdigest()==item["checksum"].split(":")[1]
            divisor=1 if name.endswith(".readnames.gz") else 4
            assert lines%divisor==0
            out=dict(source_archive="10.5281/zenodo.13363154",file=name,source=item["links"]["self"],bytes=n,md5=m.hexdigest(),sha256=h.hexdigest(),
                complete_reference_readback=True,format="One fragment name per line" if divisor==1 else "One four-line FASTQ record per fragment in the first mate",
                gzip_members=blocks+1,lines=lines,fragments=lines//divisor)
            path.write_text(json.dumps(out,indent=2)+"\n");return out
        except (requests.RequestException,OSError,zlib.error) as e:
            if attempt==4:raise
            time.sleep(2**attempt)


def main(root):
    entries=json.loads((root/"refs/record-13363154.json").read_text())["files"]
    names={s+".Left.fq.gz" for s in ("BT474","KPL4","MCF7","SKBR3")}|{"G20495.786-O.2.readnames.gz"}
    inputs=[s for s in entries if s["key"] in names];assert len(inputs)==5
    with ThreadPoolExecutor(max_workers=5) as pool:
        data=list(pool.map(lambda r:count(root,r),inputs))
    (root/"fragment-counts.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path);main(p.parse_args().stage.resolve())
