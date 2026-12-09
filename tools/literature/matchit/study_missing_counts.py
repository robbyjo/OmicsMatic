"""Test the missing-count rule suggested by the difference between published S1 and the released script.

This sensitivity admits an autosomal exon if every recorded gain/loss count is <=10.
The published software's original requirement of two observed counts is preserved separately.
"""
import argparse
from collections import Counter,defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import Request,urlopen
from study_final_inputs import FASTA, FAI


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def make(root,dest):
    raw=read(root/"source/xgen_plus_spikein.GRCh38.mcas.count.bed")
    known=read(root/"empirical/final-y/exons.tsv")
    key=lambda r:(r["CHR"],r["start"],r["end"])
    by_key={key(r):r for r in known if r["chrY"]=="0"}
    selected=[];extra=defaultdict(list)
    for i,r in enumerate(raw,1):
        if r["CHR"] in ("chrX","chrY") or any(r[k]!="NA" and int(r[k])>10 for k in ("n_gain","n_loss")):
            continue
        annot=dict(id=str(i),CHR=r["CHR"],start=r["start"],end=r["end"],
                   length=str(int(r["end"])-int(r["start"])),GC=None,chrY="0")
        if key(r) in by_key:
            annot["GC"]=by_key[key(r)]["GC"]
        else:
            assert "NA" in (r["n_gain"],r["n_loss"])
            extra[r["CHR"]].append(annot)
        selected.append(annot)
    index=urlopen(FAI,timeout=60).read()
    assert len(index)==160928
    fai={r[0]:list(map(int,r[1:5])) for r in csv.reader(index.decode().splitlines(),delimiter="\t")}
    ranges=[];new=[]
    for chrom,rows in extra.items():
        _,base,nb,width=fai[chrom]
        offset=lambda n:base+n//nb*width+n%nb
        first=min(int(r["start"])-1 for r in rows)
        last=max(int(r["end"])-1 for r in rows)
        lo,hi=offset(first),offset(last)
        with urlopen(Request(FASTA,headers={"Range":f"bytes={lo}-{hi}","Accept-Encoding":"identity"}),timeout=90) as resp:
            assert resp.status==206
            data=resp.read()
        assert len(data)==hi-lo+1
        seq=data.replace(b"\n",b"").upper()
        assert len(seq)==last-first+1
        ranges.append(dict(chromosome=chrom,first_base_one_based=first+1,last_base_one_based=last+1,
                           bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),exons=len(rows)))
        for r in rows:
            region=seq[int(r["start"])-1-first:int(r["end"])-first]
            assert len(region)==int(r["length"])+1
            gc=region.count(b"C")+region.count(b"G")
            acgt=gc+region.count(b"A")+region.count(b"T")
            new.append((r,gc,acgt))
    raw_counts="".join(f"{n}\t{d}\n" for _,n,d in new)
    code="a<-read.table(file('stdin'));cat(sprintf('%.17g',round(a[[1]]/a[[2]],2)),sep='\\n')"
    rounded=subprocess.check_output(["Rscript","--vanilla","-e",code],input=raw_counts,text=True).splitlines()
    assert len(new)==len(rounded)==1825
    for (r,_,_),value in zip(new,rounded):
        r["GC"]=value
    all_rows=selected+[r for r in known if r["chrY"]=="1"]
    assert len(all_rows)==47983 and len({r["id"] for r in all_rows})==len(all_rows)
    dest.mkdir()
    with (dest/"exons.tsv").open("x",newline="") as f:
        table=csv.DictWriter(f,fieldnames=list(all_rows[0]),delimiter="\t",lineterminator="\n")
        table.writeheader(); table.writerows(all_rows)
    with (dest/"preparation.json").open("x") as f:
        json.dump(dict(scope="Sensitivity retaining missing counts when all recorded counts pass; the authors' source requires both gain and loss counts.",
                       autosomal_candidates=len(selected),added_autosomal_candidates=len(new),final_y=len(all_rows)-len(selected),
                       fasta_generation="1575676516681666",fasta_index_generation="1575676516578189",
                       source_range_checksums=ranges,exons_sha256=hashlib.sha256((dest/"exons.tsv").read_bytes()).hexdigest()),f,indent=2)
        f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("dest",type=Path)
    a=p.parse_args();make(a.root,a.dest)
