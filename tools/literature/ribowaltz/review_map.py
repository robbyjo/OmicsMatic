"""Rebuild measured GEO footprint panels with 2015 GENCODE transcript coordinates."""
import argparse
import concurrent.futures
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess

BOWTIE=Path.home()/".local/opt/omicsmatic/bowtie2-studies/2.2.6"
LIBS={"mcf7":("human","AGATCGGAAGAGC"),"mouse1":("mouse","CTGTAGGCACCA"),"mouse2":("mouse","CTGTAGGCACCA")}
LIMIT=500000


def reference(root,species):
    d=root/"mapping"/species;d.mkdir(parents=True,exist_ok=True)
    annot={}
    with gzip.open(root/"refs"/(species+".pc.fa.gz"),"rt") as f:
        for line in f:
            if line.startswith(">"):
                parts=line.rstrip().split("|")
                cds=next((p for p in parts if p.startswith("CDS:")),None)
                if not cds:continue
                a,b=map(int,cds[4:].split("-"))
                annot[parts[0][1:]]=(a,b,int(parts[6]))
    with (d/"annotation.tsv").open("w") as out:
        out.write("transcript\tl_utr5\tl_cds\tl_utr3\n")
        for t,(a,b,size) in annot.items():out.write(f"{t}\t{a-1}\t{b-a+1}\t{size-b}\n")
    with gzip.open(root/"refs"/(species+".all.fa.gz"),"rt") as f,(d/"all.fa").open("w") as out:
        for line in f:
            out.write((line.split("|")[0]+"\n") if line.startswith(">") else line)
    with (d/"build.log").open("w") as log:
        subprocess.run([str(BOWTIE/"bowtie2-build-s"),"-q",str(d/"all.fa"),str(d/"ref")],
                       check=True,stdout=log,stderr=subprocess.STDOUT)
    return annot


def footprint(root,name,species,linker,annot):
    d=root/"mapping"/name;d.mkdir(parents=True,exist_ok=True)
    kept=0
    with gzip.open(root/"refs"/(name+".fastq.gz.prefix"),"rb") as f,(d/"reads.fastq").open("wb") as out:
        for i in range(LIMIT):
            header,sequence,plus,quality=(f.readline().rstrip() for _ in range(4))
            assert header.startswith(b"@") and plus.startswith(b"+") and len(sequence)==len(quality)
            end=sequence.find(linker.encode())
            if end<20:continue
            # Minimum 20 bases prior to trimming the first nucleotide matches the stated order.
            out.write(b"@"+str(i).encode()+b"\n"+sequence[1:end]+b"\n+\n"+quality[1:end]+b"\n");kept+=1
    cmd=[str(BOWTIE/"bowtie2-align-s"),"-p","3","-x",str(root/"mapping"/species/"ref"),"-U",str(d/"reads.fastq"),"--no-unal"]
    unique=set();counts={"raw":LIMIT,"adapter_trimmed":kept,"aligned":0,"reverse":0,"noncoding":0,"gapped_or_clipped":0,"duplicate":0}
    with (d/"align.log").open("w") as log,subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=log,text=True) as p:
        for line in p.stdout:
            if line.startswith("@"):continue
            x=line.rstrip().split("\t");flag=int(x[1]);t=x[2]
            if flag&4:continue
            counts["aligned"]+=1
            if flag&16:counts["reverse"]+=1;continue
            if t not in annot:counts["noncoding"]+=1;continue
            if not re.fullmatch(r"\d+M",x[5]):counts["gapped_or_clipped"]+=1;continue
            a=int(x[3]);length=int(x[5][:-1]);key=(t,a,length)
            if key in unique: counts["duplicate"]+=1
            else: unique.add(key)
        assert p.wait()==0
    with gzip.open(d/"fragments.tsv.gz","wt") as f:
        f.write("sample\ttranscript\tend5\tend3\tlength\tcds_start\tcds_stop\n")
        for t,a,length in sorted(unique):
            begin,stop,_=annot[t];f.write(f"{name}\t{t}\t{a}\t{a+length-1}\t{length}\t{begin}\t{stop}\n")
    counts["retained_unique_forward_coding"]=len(unique)
    (d/"measurement.json").write_text(json.dumps(counts,indent=2)+"\n")
    return counts


def run(root):
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        groups={species:pool.submit(reference,root,species) for species in ["human","mouse"]}
        calls=[pool.submit(footprint,root,n,s,a,groups[s].result()) for n,(s,a) in LIBS.items()]
        for call in calls: print(call.result(),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("root",type=Path)
    run(ap.parse_args().root.resolve())
