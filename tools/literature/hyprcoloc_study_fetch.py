"""Retrieve aggregate BGZF/Tabix region records from the public FinnGen and GWAS Catalog releases."""
import argparse
import gzip
import hashlib
import io
import json
import struct
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LOCI = {
    "GCKR": ("VLDL-TG", "GCST90302125", 2, 26438494, 29162228),
    "ABCG8": ("IDL-CE", "GCST90301977", 2, 42921344, 44599582),
    "ABCB11": ("FreeC", "GCST90301963", 2, 168776028, 170333556),
    "ABCB1": ("S-HDL-PL_percent", "GCST90302088", 7, 86586931, 87633366),
    "CYP7A1": ("XL-HDL-TG", "GCST90302136", 8, 58811697, 59902570),
    "SERPINA1": ("GlycA", "GCST90301968", 14, 93947966, 95438028),
    "HNF4A": ("S-HDL-P", "GCST90302086", 20, 42271647, 46842197),
}
CHAIN = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
ICP = "https://storage.googleapis.com/finngen-public-data-r7/summary_stats/finngen_R7_O15_ICP.gz"


def request(url, bounds=None):
    headers = {} if bounds is None else {"Range":f"bytes={bounds[0]}-{bounds[1]}"}
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=90) as response:
                if bounds and (response.status != 206 or not response.headers.get("Content-Range","").startswith(f"bytes {bounds[0]}-")):
                    raise ValueError("Remote server did not return the requested range")
                return response.read()
        except OSError:
            if attempt == 2:
                raise


def locus_bounds(chain, chrom, left, right):
    covered = []
    valid = False
    for line in gzip.decompress(chain).decode().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "chain":
            _, _, target, _, strand, a, _, query, size, qs, b, _, _ = fields
            valid = target == query == f"chr{chrom}" and strand == "+"
            t, q, qsize = int(a), int(b), int(size)
        elif valid:
            length = int(fields[0])
            l, r = max(left-1,t), min(right,t+length)
            if l < r:
                x, y = q+l-t, q+r-t
                covered.append((x,y) if qs == "+" else (qsize-y,qsize-x))
            if len(fields)>1:
                t += length + int(fields[1])
                q += length + int(fields[2])
    if not covered:
        raise ValueError("Interval did not map on the expected chromosome")
    return min(a for a,b in covered)+1, max(b for a,b in covered)


def virtual_chunks(index, chrom, left, right):
    f=io.BytesIO(gzip.decompress(index))
    assert f.read(4)==b"TBI\1"
    def unpack(fmt):
        return struct.unpack("<"+fmt, f.read(struct.calcsize("<"+fmt)))
    n, _, _, _, _, _, _, length = unpack("8i")
    names = f.read(length).rstrip(b"\0").decode().split("\0")
    name = next(x for x in (str(chrom),f"chr{chrom}") if x in names)
    start,end=left-1,right-1
    bins={0}
    for offset,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
        bins.update(range(offset+(start>>shift),offset+(end>>shift)+1))
    for ref in range(n):
        chunks=[]
        for _ in range(unpack("i")[0]):
            b,c=unpack("Ii")
            block=[unpack("QQ") for _ in range(c)]
            if b in bins:
                chunks.extend(block)
        linear=[unpack("Q")[0] for _ in range(unpack("i")[0])]
        if ref != names.index(name):
            continue
        bottom=linear[min(len(linear)-1,start>>14)] if linear else 0
        matches=[(max(a,bottom),b) for a,b in chunks if b>bottom]
        if not matches:
            raise ValueError("Empty source interval")
        return min(a for a,b in matches)>>16, max(b for a,b in matches)>>16
    raise ValueError("Chromosome absent")


def decompress_complete(data):
    chunks=[]
    while data:
        decoder=zlib.decompressobj(31)
        fragment=decoder.decompress(data)
        if not decoder.eof:
            break
        chunks.append(fragment)
        data=decoder.unused_data
    return b"".join(chunks)


def extract(url, index, chrom, left, right, output):
    first,last=virtual_chunks(index, chrom, left, right)
    header=decompress_complete(request(url,(0,65535))).splitlines(keepends=True)[0]
    payload=request(url,(first,last+65535))
    rows=[]
    previous=0
    for line in decompress_complete(payload).splitlines(keepends=True):
        cells=line.split(b"\t",2)
        if len(cells)<3 or cells[0].lstrip(b"#").removeprefix(b"chr")!=str(chrom).encode() or not cells[1].isdigit():
            continue
        pos=int(cells[1])
        if left<=pos<=right:
            assert previous<=pos
            previous=pos;rows.append(line)
    if not rows:
        raise ValueError("No complete matching source records")
    with gzip.GzipFile(filename="", mode="wb", fileobj=output.open("xb"),mtime=0) as out:
        out.write(header)
        out.writelines(rows)
    return dict(url=url, build="GRCh38", region=[chrom,left,right], rows=len(rows),
                sha256=hashlib.sha256(output.read_bytes()).hexdigest(),bytes=output.stat().st_size,
                source_byte_interval=[first,last+65535],source_byte_interval_sha256=hashlib.sha256(payload).hexdigest(),
                index_sha256=hashlib.sha256(index).hexdigest())


def fetch(root):
    root.mkdir(parents=True,exist_ok=True)
    chain=request(CHAIN);(root/'hg19ToHg38.over.chain.gz').write_bytes(chain)
    f_index=request(ICP+'.tbi')
    def one(item):
        locus,(trait,acc,chrom,a,b)=item
        left,right=locus_bounds(chain,chrom,a,b)
        catgroup="GCST90301001-GCST90302000" if int(acc[-4:])<=2000 else "GCST90302001-GCST90303000"
        url=f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{catgroup}/{acc}/harmonised/{acc}.h.tsv.gz"
        meta=request(url+'-meta.yaml');(root/(locus+'-meta.yaml')).write_bytes(meta)
        obj=extract(url,request(url+'.tbi'),chrom,left,right,root/(locus+'-nmr.tsv.gz'))
        icp=extract(ICP,f_index,chrom,left,right,root/(locus+'-icp.tsv.gz'))
        return locus,dict(hg19_bounds=[a,b],trait=trait,accession=acc,nmr=obj,icp=icp)
    with ThreadPoolExecutor(max_workers=4) as pool:
        bank=dict(pool.map(one,LOCI.items()))
    (root/'ranges.json').write_text(json.dumps(bank,indent=2)+'\n')


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("out",type=Path)
    fetch(ap.parse_args().out)
