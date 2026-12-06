"""Stage all reads overlapping the release's exome VerifyBamID sites and an exact interval of its public dbSNP resource."""
import argparse
import concurrent.futures
from pathlib import Path
import json
import os
import subprocess
import shutil
import urllib.request
from original_benchmark import URL, get_range


def population_panel(root):
    sample=root/"work/population"
    sample.mkdir(exist_ok=True)
    size = 8582414634
    cram=sample/"NA12878.exome.cram"
    if not cram.exists():
        temp=sample/"NA12878.exome.downloading"
        block=32*1024*1024
        with temp.open("xb") as out:
            out.truncate(size)
        fd=os.open(temp,os.O_WRONLY)
        def part(lo):
            hi=min(lo+block,size)
            data,_=get_range(lo,hi,size)
            if os.pwrite(fd,data,lo)!=hi-lo: raise IOError("Incomplete local CRAM write")
        try:
            with concurrent.futures.ThreadPoolExecutor(5) as pool:
                for _ in pool.map(part,range(0,size,block)):pass
        finally:os.close(fd)
        subprocess.run(["samtools","quickcheck","-v",str(temp)],check=True)
        temp.rename(cram)
    idx=sample/"NA12878.exome.cram.crai"
    if not idx.exists():os.link(root/"refs/public/NA12878.exome.cram.crai",idx)
    bed=root/"work/native-subset/BroadExome.1000g.phase3.100k.b38.vcf.gz.dat.bed"
    bam=sample/"NA12878.all-exome-marker-reads.bam"
    if bam.exists():raise FileExistsError(bam)
    subprocess.run(["samtools","view","-@","4","-T",str(root/"refs/public/Homo_sapiens_assembly38.fasta"),"-M","-L",str(bed),"-b","-o",str(bam),str(cram)],check=True)
    subprocess.run(["samtools","index","-@","2",str(bam)],check=True)
    print("All-site read extraction complete",flush=True)


def dbsnp(root):
    info=next(r for r in json.loads((root/"work/test-input-admission.json").read_text()) if r["uri"].endswith("assembly38.dbsnp138.vcf"))
    u="https://storage.googleapis.com/"+info["bucket"]+"/"+info["name"]+"?generation="+info["generation"]
    size=int(info["size"])
    def fetch(lo,hi):
        req=urllib.request.Request(u,headers={"Range":f"bytes={lo}-{hi-1}"})
        with urllib.request.urlopen(req,timeout=120) as src:
            if src.status!=206 or src.headers["Content-Range"]!=f"bytes {lo}-{hi-1}/{size}": raise ValueError("Incorrect dbSNP range response")
            data=src.read()
        if len(data)!=hi-lo:raise IOError("Truncated dbSNP range")
        return data
    schema=fetch(0,1<<20).splitlines()
    header=[x for x in schema if x.startswith(b"#")]
    if not header[-1].startswith(b"#CHROM\t"): raise ValueError("Missing VCF header")
    order={line.split(b"ID=")[1].split(b",")[0]:i for i,line in enumerate(header) if line.startswith(b"##contig=<ID=")}
    if b"chr20" not in order:
        order={l.split("\t")[0].encode():n for n,l in enumerate((root/"refs/public/Homo_sapiens_assembly38.fasta.fai").read_text().splitlines())}
    def key(line):
        col=line.split(b"\t",3)
        return order[col[0]], int(col[1])
    def lower(position):
        lo,hi=0,size
        while hi-lo>2*(1<<20):
            mid=(lo+hi)//2; lines=fetch(mid,min(mid+131072,size)).splitlines()
            if key(lines[1])<(order[b"chr20"],position):lo=mid
            else:hi=mid+len(lines[0])+1
        return lo,hi
    lo,_=lower(1);_,hi=lower(2000001)
    body=fetch(lo,hi).splitlines()[1:-1]
    chosen=[l for l in body if (order[b"chr20"],1)<=key(l)<(order[b"chr20"],2000001)]
    if not chosen or not any(key(l)<(order[b"chr20"],1) for l in body) or not any(key(l)>=(order[b"chr20"],2000001) for l in body):
        raise ValueError("Region not enclosed by verified neighboring records")
    plain=root/"work/benchmark/chr20-first2Mb.dbsnp138.vcf"
    plain.write_bytes(b"\n".join(header+chosen)+b"\n")
    subprocess.run(["bgzip",str(plain)],check=True)
    subprocess.run(["tabix","-p","vcf",str(plain)+".gz"],check=True)
    print("dbSNP source rows",len(chosen),flush=True)


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("--root",required=True,type=Path)
    a.add_argument("operation",choices=["panel","dbsnp"])
    args=a.parse_args()
    (population_panel if args.operation=="panel" else dbsnp)(args.root)
