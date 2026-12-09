"""Construct an xGen sensitivity input from the 173 Y exons actually published in Table S1."""
import argparse
import base64
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import Request,urlopen

BASE="https://storage.googleapis.com/download/storage/v1/b/gcp-public-data--broad-references/o/hg38%2Fv0%2FHomo_sapiens_assembly38.fasta"
FASTA=BASE+"?generation=1575676516681666&alt=media"
FAI=BASE+".fai?generation=1575676516578189&alt=media"


def prepare(root,out):
    inputs=root/"empirical/inputs"
    with (inputs/"exons.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    key=lambda r:(r["CHR"],r["start"],r["end"])
    y={key(r):r for r in rows if r["chrY"]=="1"}
    controls=[r for r in rows if r["chrY"]=="0"]
    with (root/"source/exome_capture_matched_intervals.groups.bed").open() as f:
        pub=[tuple(r[:3]) for r in csv.reader(f,delimiter="\t") if r[3]=="1"]
    with (root/"source/xgen_plus_spikein.GRCh38.mcas.count.bed").open() as f:
        source_id={key(r):str(i) for i,r in enumerate(csv.DictReader(f,delimiter="\t"),1) if r["CHR"]=="chrY"}
    index=urlopen(FAI,timeout=60).read()
    assert len(index)==160928 and base64.b64encode(hashlib.md5(index).digest()).decode()=="92NxsRNzSlbN4ja8A3LeCg=="
    fai={r[0]:list(map(int,r[1:5])) for r in csv.reader(index.decode().splitlines(),delimiter="\t")}
    added=[]
    for chr_,start,end in pub:
        k=(chr_,start,end)
        if k in y:
            assert y[k]["id"]==source_id[k]
            continue
        start0,end1=int(start)-1,int(end)
        _,base,nb,width=fai[chr_]
        offset=lambda n:base+n//nb*width+n%nb
        lo,hi=offset(start0),offset(end1-1)
        req=Request(FASTA,headers={"Range":f"bytes={lo}-{hi}","Accept-Encoding":"identity"})
        with urlopen(req,timeout=60) as response:
            assert response.status==206
            seq=response.read().replace(b"\n",b"").upper()
        assert len(seq)==end1-start0
        gc=seq.count(b"G")+seq.count(b"C")
        acgt=sum(seq.count(bytes([b])) for b in b"ACGT")
        r_code="a<-as.numeric(commandArgs(TRUE));cat(sprintf('%.17g',round(a[1]/a[2],2)))"
        fraction=subprocess.check_output(["Rscript","--vanilla","-e",r_code,str(gc),str(acgt)],text=True)
        y[k]=dict(id=source_id[k],CHR=chr_,start=start,end=end,length=str(int(end)-int(start)),GC=fraction,chrY="1")
        added.append(dict(chr=chr_,start=start,end=end,id=source_id[k],gc_bases=gc,acgt_bases=acgt,rounded_gc=float(fraction)))
    result=controls+[y[k] for k in pub]
    assert len(result)==46158 and len(added)==2 and len(set(r["id"] for r in result))==len(result)
    out.mkdir()
    with (out/"exons.tsv").open("x",newline="") as stream:
        t=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        t.writeheader();t.writerows(result)
    with (out/"preparation.json").open("x") as stream:
        json.dump(dict(autosomal_candidates=len(controls),published_y=len(pub),new_y=added,
                       fasta_index=FAI,fasta_index_sha256=hashlib.sha256(index).hexdigest(),
                       exons_sha256=hashlib.sha256((out/"exons.tsv").read_bytes()).hexdigest()),stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();prepare(a.root,a.out)
