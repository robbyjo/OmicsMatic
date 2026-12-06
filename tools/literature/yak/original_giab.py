"""Recover the complete released HG002 MHC haplotigs and exact byte ranges of the two parental BAMs."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import time
from urllib.request import Request, urlopen

import pysam

COMMIT="5055b4c01af69483709883b2f82fdf208e75d0ec"
CHILD="https://raw.githubusercontent.com/NCBI-Hackathons/TheHumanPangenome/"+COMMIT+"/MHC/assembly/MHCv1.1/"
GIAB="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/"
PARENTS={"HG003":"HG003_NA24149_father","HG004":"HG004_NA24143_mother"}
CHR="chr6"
BEGIN=28_000_000
END=34_000_000


def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(2<<20),b""):h.update(b)
    return h.hexdigest()


def get(path,url,bounds=None,restored=None):
    if restored is not None:
        row=restored[path.name]
        if row["source"]!=url or path.stat().st_size!=row["bytes"] or digest(path)!=row["sha256"]:
            raise ValueError("Restored source does not match release lock: "+path.name)
        if bounds and (row["byte_start"],row["byte_end_inclusive"])!=bounds:
            raise ValueError("Source index no longer addresses the recorded byte range")
        return {k:v for k,v in row.items() if k in {"name","source","bytes","sha256","byte_start","byte_end_inclusive","source_bytes"}}
    info={}
    for attempt in range(4):
        try:
            headers={} if bounds is None else {"Range":f"bytes={bounds[0]}-{bounds[1]}","Accept-Encoding":"identity"}
            with urlopen(Request(url,headers=headers),timeout=180) as response, path.open("wb") as out:
                if bounds:
                    if response.status!=206:raise ValueError("Byte-range response was not HTTP 206")
                    parsed=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",response.headers["Content-Range"])
                    if not parsed or tuple(map(int,parsed.groups()[:2]))!=bounds:raise ValueError("Incorrect Content-Range")
                    info=dict(byte_start=bounds[0],byte_end_inclusive=bounds[1],source_bytes=int(parsed[3]))
                shutil.copyfileobj(response,out,2<<20)
            if bounds and path.stat().st_size!=bounds[1]-bounds[0]+1:raise ValueError("Truncated source range")
            return dict(name=path.name,source=url,bytes=path.stat().st_size,sha256=digest(path),**info)
        except OSError:
            if attempt==3: raise
            time.sleep(2**attempt)


def bounds(bai,tid):
    with bai.open("rb") as f:
        def u32():return struct.unpack("<I",f.read(4))[0]
        assert f.read(4)==b"BAI\1" and tid<u32()
        for ref in range(tid+1):
            for _ in range(u32()):
                f.read(4)
                f.seek(16*u32(),1)
            n=u32()
            if ref!=tid: f.seek(8*n,1);continue
            linear=struct.unpack("<"+"Q"*n,f.read(8*n))
    a,b=linear[(BEGIN>>14)-2],linear[(END>>14)+3]
    if not 0<a<b:raise ValueError("Missing index coverage surrounding complete preselected interval")
    return a,b


def read_exact(stream,n):
    val=stream.read(n)
    if len(val)!=n:raise ValueError("Incomplete BAM data")
    return val


def bam_header(file):
    with pysam.BGZFile(str(file),"rb") as f:
        raw=read_exact(f,4)
        if raw!=b"BAM\1":raise ValueError("Missing public BAM magic")
        def block():
            n=read_exact(f,4)
            return n+read_exact(f,struct.unpack("<i",n)[0])
        raw+=block()
        nr=read_exact(f,4)
        raw+=nr
        names=[]
        for _ in range(struct.unpack("<i",nr)[0]):
            entry=block()
            names.append(entry[4:-1].decode())
            raw+=entry+read_exact(f,4)
    return raw,names


def parent(sample,refs,private,restored):
    bam=GIAB+PARENTS[sample]+"/NIST_Illumina_2x250bps/novoalign_bams/"+sample+".GRCh38.2x250.bam"
    index=refs/(sample+".bam.bai")
    header=refs/(sample+".bam-header.bin")
    chunk=refs/(sample+".bam-range.bin")
    sources=[get(index,bam+".bai",restored=restored),get(header,bam,(0,524287),restored)]
    head,names=bam_header(header)
    tid=names.index(CHR)
    start,stop=bounds(index,tid)
    lo,hi=start>>16,(stop>>16)+65535
    sources.append(get(chunk,bam,(lo,hi),restored))
    if sources[1]['source_bytes']!=sources[2]['source_bytes']:raise ValueError("BAM changed between requests")
    subset=private/(sample+".interval-with-flanks.bam")
    first=last=None
    with pysam.BGZFile(str(chunk),"rb") as f,pysam.BGZFile(str(subset),"wb") as out:
        f.seek(start&65535)
        out.write(head)
        while True:
            length=read_exact(f,4)
            size=struct.unpack("<i",length)[0]
            if not 32<=size<=10000000:raise ValueError("Invalid BAM record boundary")
            row=read_exact(f,size)
            chrom,pos=struct.unpack_from("<ii",row)
            if chrom!=tid:raise ValueError("Unexpected adjacent chromosome in range")
            if first is None:first=pos
            last=pos
            if pos>=END:break
            out.write(length+row)
    if first>=BEGIN or last<END:raise ValueError("Did not bracket both interval endpoints")
    reads=bases=0
    output=private/(sample+".fa.gz")
    with pysam.AlignmentFile(str(subset),"rb") as f,gzip.open(output,"wt") as out:
        for row in f:
            if row.flag&0x904 or row.reference_end<=BEGIN or row.reference_start>=END:continue
            seq=row.get_forward_sequence()
            if not seq:raise ValueError("Missing original read sequence")
            reads+=1;bases+=len(seq)
            out.write(">"+sample+"_"+str(reads)+"\n"+seq+"\n")
    if not reads:raise ValueError("Zero eligible archived reads")
    return dict(objects=sources, sample=sample, primary_read_records=reads,primary_read_bases=bases,
                source_region="GRCh38 chr6:28000001-34000000", coordinates="0-based start inclusive, end exclusive in code",
                excluded_flags=0x904, first_source_alignment_start=first,last_source_alignment_start=last)


def child_assembly(refs,private):
    lengths=[]
    with (private/"HG002-MHC.fa").open("wb") as combined:
        for n in ("H1","H2"):
            path=refs/(n+"-asm.fa.gz")
            with gzip.open(path,"rb") as src:
                shutil.copyfileobj(src,combined,1<<20)
            with pysam.FastxFile(str(path)) as f:
                for i,rec in enumerate(f,1):
                    lengths.append(dict(haplotype=n,contig=i,bases=len(rec.sequence)))
    if len(lengths)<2:raise ValueError("Incomplete diploid assembly")
    return lengths


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True);p.add_argument("--private",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--verified-references",type=Path,help="Use only the already restored, checksum-verified original sources")
    a=p.parse_args();a.refs.mkdir(parents=True,exist_ok=True);a.private.mkdir(parents=True,exist_ok=True)
    restored={r["name"]:r for r in json.loads(a.verified_references.read_text())["objects"]} if a.verified_references else None
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        samples={s:ex.submit(parent,s,a.refs,a.private,restored) for s in PARENTS}
        haps={i:ex.submit(get,a.refs/(i+"-asm.fa.gz"),CHILD+i+"-asm.fa.gz",None,restored) for i in ("H1","H2")}
        studies=[f.result() for f in samples.values()]
        originals=[f.result() for f in haps.values()]
    all_sources=originals+[o for s in studies for o in s.pop("objects")]
    lengths=child_assembly(a.refs,a.private)
    with a.out.open("x") as f:
        json.dump(dict(status="PASS",source_commit=COMMIT,objects=all_sources,parents=studies,child_contigs=lengths),f,indent=2)
        f.write("\n")


if __name__=="__main__":main()
