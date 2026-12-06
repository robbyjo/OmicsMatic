"""Recover complete indexed, public 4DN chromosome-pair BGZF blocks for a bounded study check."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct
import urllib.request
import zlib


def index(path, target):
    with gzip.open(path,"rb") as fp:
        magic = fp.read(8)
        if magic != b"PX2.002\x01":
            raise ValueError("Expected the original 4DN Pairix 002 index")
        n, lines = struct.unpack("<II",fp.read(8))
        config = struct.unpack("<10I",fp.read(40))
        names = fp.read(struct.unpack("<I",fp.read(4))[0]).rstrip(b"\0").decode().split("\0")
        assert n==len(names) and target in names
        for name in names:
            bins = struct.unpack("<I",fp.read(4))[0]
            lo, hi = None, None
            for _ in range(bins):
                _, count = struct.unpack("<II",fp.read(8))
                chunks = fp.read(16*count)
                if name == target:
                    for a,b in struct.iter_unpack("<QQ",chunks):
                        lo = a if lo is None else min(a,lo)
                        hi = b if hi is None else max(b,hi)
            blocks = struct.unpack("<I",fp.read(4))[0]
            fp.read(8*blocks)
            if name==target:
                assert lo is not None and lo<hi
                return lo,hi,lines


def http_range(url,start,end):
    req = urllib.request.Request(url,headers={"Range":f"bytes={start}-{end}"})
    with urllib.request.urlopen(req,timeout=90) as res:
        expected=f"bytes {start}-{end}/"
        if res.status!=206 or not res.headers.get("Content-Range","").startswith(expected):
            raise ValueError("Provider did not honor the exact requested range")
        data=res.read()
        assert len(data)==end-start+1
        return data


def fetch(url, idx, chrom, sources, output, restored=False):
    lo,hi,lines=index(idx,f"{chrom}|{chrom}")
    start, last = lo>>16, hi>>16
    source=sources/f"P003-{chrom}-source.bgzf"
    raw=source.read_bytes() if restored else None
    head=raw[last-start:last-start+18] if restored else http_range(url,last,last+17)
    assert head[:4]==b"\x1f\x8b\x08\x04"
    last_size=struct.unpack_from("<H",head,16)[0]+1
    end=last+last_size-1
    if restored:
        if len(raw)!=end-start+1:
            raise ValueError("Restored BGZF size differs from the original indexed range")
    else:
        raw=http_range(url,start,end)
        with source.open("xb") as out:
            out.write(raw)
    # The first and last indexed BGZF blocks may also contain adjacent chromosome-pair groups.
    pieces=[]
    offset=0
    while offset<len(raw):
        size=struct.unpack_from("<H",raw,offset+16)[0]+1
        block=zlib.decompress(raw[offset:offset+size],wbits=31)
        left=(lo & 65535) if offset==0 else 0
        right=(hi & 65535) if start+offset==last else len(block)
        pieces.append(block[left:right])
        offset+=size
    assert offset==len(raw)
    rows=b"".join(pieces).splitlines()
    distances=Counter()
    with gzip.open(output,"wb") as out:
        for line in rows:
            f=line.split(b"\t")
            assert f[1]==chrom.encode() and f[3]==chrom.encode() and len(f)>=7
            delta=abs(int(f[4])-int(f[2]))
            distances["short_lt_1kb" if delta<1000 else "long_ge_1kb"]+=1
            out.write(line+b"\n")
    return dict(chromosome=chrom, all_source_index_lines=lines, complete_chromosome_pairs=len(rows),
                first_virtual_offset=lo, end_virtual_offset=hi, source_range_start=start,source_range_end=end,
                bytes=len(raw),sha256=sha256(raw).hexdigest(), separation_counts=distances)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--url",help="Original public pairs URL supporting byte ranges")
    mode.add_argument("--restored-block",action="store_true",help="Decode the original block from the study reference bundle offline")
    for k in ["index","sources","output","receipt"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--chromosome",default="chr21")
    args=p.parse_args()
    if args.output.exists() or args.receipt.exists():
        raise SystemExit("Use new output and receipt paths.")
    summary=fetch(args.url,args.index,args.chromosome,args.sources,args.output,args.restored_block)
    with args.receipt.open("x") as fh:
        json.dump(summary,fh,indent=2)
        fh.write("\n")
