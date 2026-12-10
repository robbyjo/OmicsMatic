"""Rebuild P187 cell-type peak masks and the comparison's GENCODE release 32 gene TSS."""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re
import requests

GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296875/suppl/GSE296875_"
P="mergedConsensusPeaks_peaksCalledOnMergedBams_autosomalOnly_withCellTypeOverlap.bed.gz"
SOURCES={P:GEO+P,"well1_per_barcode_metrics.csv.gz":GEO+"well1_per_barcode_metrics.csv.gz",
         "gencode.v32.annotation.gtf.gz":"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz"}


def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);a=p.parse_args()
    raw=a.root/"public";raw.mkdir(exist_ok=True);out=a.root/"annotations";out.mkdir(exist_ok=True)
    records={}
    for name,url in SOURCES.items():
        dst=raw/name
        if not dst.is_file():
            r=requests.get(url,timeout=120);r.raise_for_status();dst.write_bytes(r.content)
        records[name]={"url":url,"bytes":dst.stat().st_size,"sha256":digest(dst)}
    chrom={f"chr{i}" for i in range(1,23)}|{"chrX","chrY"};tss=[]
    with gzip.open(raw/"gencode.v32.annotation.gtf.gz","rt") as stream:
        for line in stream:
            if line.startswith("#"):continue
            f=line.rstrip().split("\t")
            if f[2]!="gene" or f[0] not in chrom:continue
            t=int(f[3])-1 if f[6]=="+" else int(f[4])-1
            gene=re.search('gene_id "([^"]+)"',f[8]).group(1)
            tss.append((f[0],t,t+1,gene,"0",f[6]))
    with (out/"gencode32-gene-tss.bed").open("w") as h:
        for row in sorted(tss):h.write("\t".join(map(str,row))+"\n")
    masks=defaultdict(list)
    with gzip.open(raw/P,"rt") as stream:
        for line in stream:
            f=line.rstrip().split("\t")
            for name in ["consensus",*f[4].split(",")]:masks[name].append("\t".join(f[:4])+"\n")
    for k,v in masks.items():(out/(k+".bed")).write_text("".join(v))
    report={"sources":records,"TSS_count":len(tss),"peak_counts":{k:len(v) for k,v in masks.items()},
            "annotations":{f.name:digest(f) for f in out.glob("*.bed")}}
    (a.root/"annotation-sources.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
