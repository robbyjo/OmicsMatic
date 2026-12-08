"""Stage an aligned human benchmark and two read-order test panels; do not export read identifiers."""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

def write_bam(path, headers, lines):
    out=subprocess.run(["samtools","view","--no-PG","-b","-o",str(path),"-"],
                       input=b"".join(headers+lines),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if out.returncode:raise RuntimeError("samtools could not assemble the name-grouped benchmark")
    return {"records":len(lines),"bytes":path.stat().st_size,"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}

def read_sam(args, stage):
    p=subprocess.run(["samtools","view","--no-PG","-h",*args],cwd=stage,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if p.returncode:raise RuntimeError("Input SAM access failed: "+p.stderr.decode(errors="replace")[:100])
    data=p.stdout.splitlines(keepends=True)
    return [l for l in data if l.startswith(b"@")],[l for l in data if not l.startswith(b"@")]

def empirical(stage, original):
    headers,rows=read_sam([str(original)],stage)
    check=collections.Counter(int(row.split(b"\t",2)[1]) for row in rows)
    assert check=={77:50000,141:50000}
    singles=[];reverse=[]
    for i in range(0,len(rows),2):
        left,right=[row.rstrip(b"\n").split(b"\t") for row in rows[i:i+2]]
        assert left[0]==right[0] and int(left[1])==77 and int(right[1])==141
        if i<4096:
            reverse.extend([b"\t".join(right+[b"ZZ:Z:earlier"])+b"\n",b"\t".join(left+[b"ZZ:Z:later",b"FF:i:4"])+b"\n"])
        singles.append(b"\t".join([left[0],b"4",*left[2:]])+b"\n")
    return {"reverse-order-with-tags":write_bam(stage/"reversed.bam",headers,reverse),
            "single-read-1":write_bam(stage/"single.bam",headers,singles)}

def mapped(stage):
    key="phase3/data/HG00096/alignment/HG00096.chrom20.ILLUMINA.bwa.GBR.low_coverage.20120522.bam"
    url="https://1000genomes.s3.amazonaws.com/"+key
    locus="20:10000000-10050000"
    headers,rows=read_sam(["-F","2304",url,locus],stage)
    pairs={}
    for l in rows:
        f=l.rstrip(b"\n").split(b"\t");flags=int(f[1])
        if flags&1 and not flags&12 and bool(flags&64)!=bool(flags&128):pairs.setdefault(f[0],[]).append((flags,l))
    complete=[]
    for group in pairs.values():
        if len(group)==2 and {flags&192 for flags,_ in group}=={64,128}:
            complete.extend(row for _,row in sorted(group,key=lambda x:x[0]&192))
    assert len(complete)>=300
    # The selected input is in adjacent mate order, as required by leeHom.
    headers=[b"\t".join([t if not t.startswith(b"SO:") else b"SO:unsorted" for t in l.rstrip(b"\n").split(b"\t")])+b"\n"
             if l.startswith(b"@HD") else l for l in headers]
    out=write_bam(stage/"mapped.bam",headers,complete)
    out.update(source_bam=url,source_index=url+".bai",locus=locus,
               extraction="Samtools view excludes secondary/supplementary alignments. Include properly matched complete primary mates whose two records are present within the window, in first/second order. Preserve bases, qualities, tags and alignment fields.",
               source_objects={})
    for u in [url,url+".bai"]:
        head=urllib.request.urlopen(urllib.request.Request(u,method="HEAD"))
        out["source_objects"][u.rsplit("/",1)[-1]]={"etag":head.headers["ETag"],"bytes":int(head.headers["Content-Length"])}
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path);p.add_argument("original",type=Path)
    args=p.parse_args()
    args.stage.mkdir(parents=True,exist_ok=True)
    report=args.stage.parent/"BAM-INPUTS.json"
    if any(args.stage.iterdir()) or report.exists():p.error("Use an empty input directory and an unused report path in its parent")
    a=empirical(args.stage,args.original)
    a["1000-genomes-mapped"]=mapped(args.stage)
    with report.open("x") as out:json.dump(a,out,indent=2);out.write("\n")
