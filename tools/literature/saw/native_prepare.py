"""Prepare a complete spatial subregion of the original SAW mouse kidney, plus discriminating count controls."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np


def sha(path):
    digest=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):
            digest.update(chunk)
    return digest.hexdigest()


def gem(path,offset,rows,exon=True):
    with gzip.open(path,"wt",encoding="utf-8",newline="\n") as out:
        out.write("#FileFormat=GEMv0.1\n#SortedBy=None\n#BinType=Bin\n#BinSize=1\n#Omics=Transcriptomics\n")
        out.write(f"#OffsetX={offset[0]}\n#OffsetY={offset[1]}\n")
        out.write("geneID\tx\ty\tMIDCount"+("\tExonCount" if exon else "")+"\n")
        for row in rows:
            out.write("\t".join(map(str,row))+"\n")


def prepare(source,output):
    output.mkdir(parents=True,exist_ok=False)
    bounds=(12007,12519,13013,13525)
    result={}
    with h5py.File(source,"r") as h:
        g=h["geneExp/bin1"]
        genes=g["gene"][:]
        offsets=genes["offset"].astype(np.int64)+genes["count"].astype(np.int64)
        assert int(offsets[-1])==len(g["expression"])==len(g["exon"])==80242568 and len(genes)==25633
        def selected():
            for i in range(0,len(g["expression"]),1<<20):
                value=g["expression"][i:i+(1<<20)]
                x,y=value["x"],value["y"]
                ix=np.flatnonzero((x>=bounds[0])&(x<bounds[1])&(y>=bounds[2])&(y<bounds[3]))
                gene_i=np.searchsorted(offsets,ix+i,side="right")
                exons=g["exon"][i:i+len(value)]
                for k,gene in zip(ix,gene_i):
                    yield (genes["gene"][gene].decode(),int(x[k])-bounds[0],int(y[k])-bounds[2],int(value["count"][k]),int(exons[k]))
        rows=list(selected())
        assert rows
        gem(output/"kidney.gem.gz",(bounds[0],bounds[2]),rows)
        result.update(source_sha256=sha(source),source_gene_rows=len(genes),source_expression_rows=int(offsets[-1]),bounds=list(bounds),
                      retained_rows=len(rows),retained_genes=len({r[0] for r in rows}),mid=sum(r[3] for r in rows),exon=sum(r[4] for r in rows))
    special=[("A",0,0,180,130),("B",0,0,100,50),("A",0,0,12,1),("A",1,1,3,1),("Z",5,4,0,0)]
    special.extend(("G",2*(i%40),2*(i//40),4000 if i==1480 else 1,100 if i==1480 else 0) for i in range(1500))
    gem(output/"edge.gem.gz",(3,5),special)
    gem(output/"no-exon.gem.gz",(0,0),[("A",1,1,2),("B",3,6,4),("A",11,5,9)],False)
    overflow=[("A",100*(i%33),100*(i//33),7000 if i==1000 else 1) for i in range(1001)]
    overflow.extend([("B",0,0,2000000000)]*3)
    overflow.extend(("B",100*i,0,1) for i in range(1,10))
    gem(output/"overflow.gem.gz",(0,0),overflow,False)
    (output/"selection.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    prepare(a.source,a.out)
