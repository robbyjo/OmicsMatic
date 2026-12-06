"""Construct a co-registered expression, DNB and mask test from the same original mouse lane."""
import argparse
import json
from pathlib import Path
import subprocess
import h5py
import numpy as np


def prepare(gef,dnb,mask,runtime,out):
    out.mkdir(parents=True,exist_ok=False)
    origin=8192
    width=4096
    chip={}
    with dnb.open() as fh, (out/"dnb.tsv").open("x") as result:
        for line in fh:
            x,y,count=map(int,line.split())
            if (x,y) in chip:raise ValueError("Duplicated original DNB")
            chip[x,y]=count
            if origin<=x<origin+width and origin<=y<origin+width:
                result.write(f"{x-origin}\t{y-origin}\t{count}\n")
    rows=0
    molecules=0
    used=set()
    with h5py.File(gef) as hdf, (out/"regional.gem").open("x") as result:
        g=hdf["geneExp/bin1"]
        raw=g["expression"]
        dx,dy=[int(raw.attrs[n][0]) for n in ("minX","minY")]
        v=raw[:]; v["x"]+=dx; v["y"]+=dy
        occupied={(int(x),int(y)) for x,y in zip(v["x"],v["y"])}
        if not occupied<=set(chip):raise ValueError("Raw gene position absent from original DNB counts after applying source chip offsets")
        exons=g["exon"][:]
        result.write("#FileFormat=GEMv0.1\n#SortedBy=geneID\n#BinSize=1\n#OffsetX=0\n#OffsetY=0\ngeneID\tx\ty\tMIDCount\tExonCount\n")
        for gene in g["gene"][:]:
            start=int(gene["offset"]);stop=start+int(gene["count"])
            name=gene["gene"].decode()
            group=v[start:stop]
            for j in np.flatnonzero((group["x"]>=origin)&(group["x"]<origin+width)&(group["y"]>=origin)&(group["y"]<origin+width)):
                x,y,count=map(int,group[j])
                result.write(f"{name}\t{x-origin}\t{y-origin}\t{count}\t{int(exons[start+j])}\n")
                rows+=1;molecules+=count; used.add(name)
    with (out/"geftools.log").open("x") as log:
        subprocess.run([runtime/"bin/exec","cellCut","bgef","-i","regional.gem","-o","raw.gef","-O","Transcriptomics","-b","1,20,50","-t","4"],
                       cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
    from PIL import Image
    with h5py.File(out/"raw.gef") as hdf, Image.open(mask) as original_mask:
        meta=hdf["geneExp/bin1/expression"].attrs
        x0,y0,x1,y1=(int(meta[k][0]) for k in ("minX","minY","maxX","maxY"))
        if original_mask.size!=(width,width) or not (0<=x0<=x1<width and 0<=y0<=y1<width):
            raise ValueError("Different source expression/mask support")
        original_mask.crop((x0,y0,x1+1,y1+1)).save(out/"tissue-mask.tif")
    with (out/"dnb.tsv").open() as fh:
        parsed=[list(map(int,line.split())) for line in fh]
    with (out/"source.json").open("x") as fh:
        json.dump({"source_crop_origin":[origin,origin],"source_crop_width":width,"original_gef_min":[dx,dy],
           "whole_lane_occupied_expression_sites":len(occupied),"whole_lane_expression_sites_in_original_dnb_counts":len(occupied),
           "whole_lane_DNB_sites":len(chip),"original_mask_extent":[width,width],"matched_sparse_gef_extent":[x0,y0,x1,y1],"ROI_expression_records":rows,"ROI_molecules":molecules,
           "ROI_genes":len(used),"ROI_DNBs":len(parsed),"ROI_DNB_reads":sum(r[2] for r in parsed)},fh,indent=2)
        fh.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("gef","dnb","mask","runtime","out"):p.add_argument("--"+k,type=lambda s:Path(s).resolve(),required=True)
    prepare(**vars(p.parse_args()))
